#!/usr/bin/env python3
"""validation/check_anytime.py -- the anytime record of one run directory, checked.

    usage:  python3 check_anytime.py <rundir> [--stdout FILE] [--require-equal] [--tol S] [--maxtime S]
                                     [--threads N] [--source auto|h5|json]
            python3 check_anytime.py <rundir> --killed [--prefix-of RUNDIR]

<rundir> is the run's output directory: results.h5 / results.json and the per-rank files.

The anytime record (src/output/anytime.c; docs/output_formats.md, section 1) is, per rank, every strict
improvement of the best finite cost the rank evaluated, as (time, n_eval, fx) at the moment the evaluation
returned. The checks are those of
internal note 2026-10-20-anytime-trace-design. The integration runs that feed this script
are a SLURM job (the record needs real methods on real problems); the unit test of the recorder is
test_anytime.c (block 1at).

A finished run (results.h5, or results.json when h5py is missing or --source json):
  R1  every worker has a record: three 1-D arrays of one length (the group/key is there unless the
      problem has nonlinear constraints, where the record is off);
  R2  fx strictly decreasing, time and n_eval non-decreasing (n_eval strictly with --threads 1, the
      default), every n_eval >= 1, every value finite;
  R3  0 <= time <= /global/totaltime + tol. tol defaults to 2 ms plus the single-precision rounding of the
      sequential methods' cputime1 (REAL(count)/REAL(rate)), 1.2e-7 of totaltime; --tol replaces it.
      With --maxtime it also says how many rows are past <maxtime> and the best by it (a fact about the
      run-time guard, not a verdict on the record);
  R4  the lowest last fx over the workers <= /global/fx, and which case it is: equal,
      or lower (the method discarded a point it had evaluated -- a local result whose re-evaluation the
      guard refused). --require-equal makes "lower" a failure, for runs that cannot end that way;
  R5  every anytime_id<N>.csv present holds exactly worker N's rows (%.17g reads back bit for bit);
  R6  one worker (the sequential methods): at every point of the method's convergence curve the
      record's best by then (time <= t + tol) is <= the method's best -- the method never knew a value
      the record misses;
  R7  each worker's last n_eval <= its final count. With one worker that is /global/n_eval, plus one
      when the final refinement re-evaluated its point (the record counts that evaluation,
      /global/n_eval does not; "Final local refinement with" in --stdout says the refinement ran).
With HPCOPT_ANYTIME_ALL=1 (anytime_all_id<N>.csv, one line per counted evaluation):
  I1  the evaluations are numbered 1..n, no gap and no repeat;
  I2  the record is exactly the running minimum of the recordable evaluations, in the file's order:
      the same rows, the same time and fx, n_eval >= the evaluation's (equal with one thread). So for
      every T the minimum of the record over time <= T is the best evaluation made by T -- checked at
      every evaluation's time as well;
  I3  the sum of the ranks' final counts against /global/n_eval: equal, or larger by at most the number
      of final refinements --stdout shows (one per rank when no --stdout is given).
A killed run (--killed; no merged file is expected):
  K1  at least one anytime_id<N>.csv, each the header and whole lines, its rows as in R2;
  K2  --prefix-of DIR, the same seeded run left to finish: the killed run's (n_eval, fx) rows are the
      first rows of DIR's -- the kill lost no row the run had made.

Exit 0 when every check passes, 1 when one fails, 2 on a usage error. One "ok  :" or "FAIL:" line per
check, and the facts behind the verdicts indented under them.
"""

import argparse
import glob
import json
import math
import os
import re
import sys

DBL_MAX = sys.float_info.max
HEADER = "time,n_eval,fx"
ALL_HEADER = "time,n_eval,fx,recordable,site"
# The format the recorder writes, "%.17g,%ld,%.17g" (rules.py's ANYTIME_ROW says the same).
G17 = r"-?(?:\d+(?:\.\d*)?|\.\d+)(?:e[-+]\d+)?"
ROW = re.compile(r"^(%s),(\d+),(%s)$" % (G17, G17))
# The site is one of include/output/anytime.h's 1..10, on every row: a recordable row from a site
# that is not a cost-mode one is I2's to refuse, a site outside 1..10 (0, 11, 99, 010) is no line at all.
ALL_ROW = re.compile(r"^(%s),(\d+),(%s|nan|-nan|inf|-inf),([01]),([1-9]|10)$" % (G17, G17))
REFINE = re.compile(r"\[SLAVE ID=\s*(\d+)\] Final local refinement with")
# The sites that may make a row (include/output/anytime.h): the global phase, dhc/misqp, NLopt, fides, CMA-ES and
# fidesc. fides (7) since 194b16f: its callback evaluates a trial point's cost alone, in the global phase's mode, and
# the record takes it as a cost (the derivatives, at the points fides can step to, are counted only). fidesc (10)
# does the same in fidesc_eval_cost; fidesc_eval_full, with the derivatives, is counted only.
RECORDABLE_SITES = {1, 2, 6, 7, 9, 10}

FAILS = []


def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        FAILS.append(what)
    return cond


def note(what):
    print("      " + what)


# -- reading ---------------------------------------------------------------------------------------

def load_h5(path):
    import h5py
    with h5py.File(path, "r") as f:
        g = f["global"]
        glob_ = {"fx": float(g["fx"][()]), "n_eval": int(g["n_eval"][()]),
                 "totaltime": float(g["totaltime"][()])}
        workers = {}
        for name in f:
            if not name.startswith("worker_"):
                continue
            w = f[name]
            idp = int(w.attrs["idp"])
            rec = None
            if "anytime" in w:
                a = w["anytime"]
                rec = {k: [x.item() for x in a[k][()]] for k in ("time", "n_eval", "fx") if k in a}
            conv = None
            if "convergence" in w:
                c = w["convergence"]
                conv = {k: [x.item() for x in c[k][()]] for k in ("time", "n_eval", "fx") if k in c}
            workers[idp] = {"anytime": rec, "convergence": conv,
                            "is_master": int(w.attrs["is_master"]) if "is_master" in w.attrs else 0}
    return glob_, workers


def load_json(path):
    with open(path) as fh:
        j = json.load(fh)
    g = j["global"]
    glob_ = {"fx": DBL_MAX if g["fx"] is None else float(g["fx"]), "n_eval": int(g["n_eval"]),
             "totaltime": float(g["totaltime"])}
    workers = {}
    for w in j["workers"]:
        workers[int(w["idp"])] = {"anytime": w.get("anytime"), "convergence": w.get("convergence"),
                                  "is_master": int(w.get("is_master", 0))}
    return glob_, workers


def read_lines(path, header):
    """The data lines of a text file of the record, and what is wrong with its shape."""
    with open(path, "rb") as fh:
        data = fh.read()
    probs = []
    if data and not data.endswith(b"\n"):
        probs.append("the last line is not whole (no newline)")
    lines = data.decode("ascii", "replace").split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if not lines or lines[0] != header:
        probs.append("the first line is %r, not the header %r" % (lines[0] if lines else "", header))
        return [], probs
    return lines[1:], probs


def read_record_file(path):
    lines, probs = read_lines(path, HEADER)
    rec = {"time": [], "n_eval": [], "fx": []}
    for i, ln in enumerate(lines, 2):
        m = ROW.match(ln)
        if not m:
            probs.append("line %d is not time,n_eval,fx in %%.17g,%%ld,%%.17g: %r" % (i, ln))
            continue
        rec["time"].append(float(m.group(1)))
        rec["n_eval"].append(int(m.group(2)))
        rec["fx"].append(float(m.group(3)))
    return rec, probs


def read_all_file(path):
    lines, probs = read_lines(path, ALL_HEADER)
    out = []
    for i, ln in enumerate(lines, 2):
        m = ALL_ROW.match(ln)
        if not m:
            probs.append("line %d is not time,n_eval,fx,recordable,site: %r" % (i, ln))
            continue
        out.append((float(m.group(1)), int(m.group(2)), float(m.group(3)), int(m.group(4)),
                    int(m.group(5))))
    return out, probs


def rank_files(d, stem):
    """{rank: path} of <stem>_id<N>.csv in d."""
    out = {}
    for p in glob.glob(os.path.join(d, stem + "_id*.csv")):
        m = re.match(r"^%s_id(\d+)\.csv$" % re.escape(stem), os.path.basename(p))
        if m:
            out[int(m.group(1))] = p
    return out


# -- the checks -------------------------------------------------------------------------------------

def shape_problems(rec, threads):
    t, n, fx = rec.get("time"), rec.get("n_eval"), rec.get("fx")
    if t is None or n is None or fx is None:
        return ["the record lacks one of time, n_eval, fx"]
    if not (len(t) == len(n) == len(fx)):
        return ["arrays of different lengths: time %d, n_eval %d, fx %d" % (len(t), len(n), len(fx))]
    probs = []
    for i in range(len(t)):
        if not (math.isfinite(t[i]) and math.isfinite(fx[i]) and -DBL_MAX < fx[i] < DBL_MAX):
            probs.append("row %d is not finite: (%r, %r)" % (i, t[i], fx[i]))
        if n[i] < 1:
            probs.append("row %d: n_eval %d < 1" % (i, n[i]))
        if i == 0:
            continue
        if not fx[i] < fx[i - 1]:
            probs.append("row %d: fx %r is not below the row before (%r)" % (i, fx[i], fx[i - 1]))
        if t[i] < t[i - 1]:
            probs.append("row %d: time %r goes back from %r" % (i, t[i], t[i - 1]))
        if n[i] < n[i - 1] or (threads == 1 and n[i] == n[i - 1]):
            probs.append("row %d: n_eval %d after %d" % (i, n[i], n[i - 1]))
    return probs


def best_by_time(rec, T):
    """The lowest fx of the rows made at time <= T (DBL_MAX when none)."""
    best = DBL_MAX
    for t, f in zip(rec["time"], rec["fx"]):
        if t > T:
            break
        best = min(best, f)
    return best


def refinements(stdout_path):
    """{rank: number of "Final local refinement with" lines}, or None without a stdout."""
    if not stdout_path:
        return None
    out = {}
    with open(stdout_path, "rb") as fh:
        for raw in fh:
            m = REFINE.search(raw.decode("ascii", "replace"))
            if m:
                k = int(m.group(1))
                out[k] = out.get(k, 0) + 1
    return out


def check_finished(d, args):
    h5 = os.path.join(d, "results.h5")
    js = os.path.join(d, "results.json")
    src = args.source
    if src == "auto":
        src = "json"
        if os.path.exists(h5):
            try:
                import h5py  # noqa: F401
                src = "h5"
            except ImportError:
                pass
    path = h5 if src == "h5" else js
    if not ok(os.path.exists(path), "the merged file %s is there" % os.path.basename(path)):
        return
    glob_, workers = load_h5(path) if src == "h5" else load_json(path)
    tol = args.tol if args.tol is not None else 0.002 + 1.2e-7 * abs(glob_["totaltime"])
    refs = refinements(args.stdout)
    print("run %s: %s, %d worker(s), /global/fx %r, /global/n_eval %d, /global/totaltime %r, tol %.6g s"
          % (d, os.path.basename(path), len(workers), glob_["fx"], glob_["n_eval"],
             glob_["totaltime"], tol))

    # R1, R2
    recs = {k: w["anytime"] for k, w in workers.items()}
    if not ok(all(r is not None for r in recs.values()),
              "R1: every worker has a record (/worker_N/anytime, workers[k].anytime)"):
        return
    rows = {k: len(r.get("fx", [])) for k, r in recs.items()}
    note("rows per worker: %s" % ", ".join("%d: %d" % (k, rows[k]) for k in sorted(rows)))
    bad = {k: shape_problems(r, args.threads) for k, r in recs.items()}
    ok(all(not p for p in bad.values()),
       "R2: fx strictly decreasing, time and n_eval non-decreasing%s, all finite"
       % (" (n_eval strictly: one thread)" if args.threads == 1 else ""))
    for k in sorted(bad):
        for p in bad[k][:5]:
            note("worker %d: %s" % (k, p))

    # R3
    out = []
    for k, r in recs.items():
        for t in r["time"]:
            if not (0.0 <= t <= glob_["totaltime"] + tol):
                out.append("worker %d: time %r" % (k, t))
    ok(not out, "R3: every time in [0, totaltime + tol] = [0, %.9g]" % (glob_["totaltime"] + tol))
    for p in out[:5]:
        note(p)
    last_t = [r["time"][-1] for r in recs.values() if r["time"]]
    if last_t:
        note("the last row is at %.6f s; totaltime %.6f s" % (max(last_t), glob_["totaltime"]))
    if args.maxtime is not None:
        # Not a property of the record but of the run-time guard, which refuses every evaluation once
        # <maxtime> has passed (from initTIME, a few ms before the sequential methods' own origin): a
        # row past it is an evaluation the guard let through. Said, not judged.
        late = sum(1 for r in recs.values() for t in r["time"] if t > args.maxtime)
        at = min([f for r in recs.values() for t, f in zip(r["time"], r["fx"]) if t <= args.maxtime]
                 or [DBL_MAX])
        note("maxtime %g s: %d row(s) after it; the best by it %r" % (args.maxtime, late, at))

    # R4
    lasts = {k: r["fx"][-1] for k, r in recs.items() if r["fx"]}
    if not lasts:
        ok(glob_["fx"] >= DBL_MAX, "R4: no worker made a row, and /global/fx says no evaluation succeeded")
    else:
        kbest = min(lasts, key=lambda k: lasts[k])
        best = lasts[kbest]
        ok(best <= glob_["fx"], "R4: the lowest last fx (worker %d, %r) <= /global/fx (%r)"
           % (kbest, best, glob_["fx"]))
        if best == glob_["fx"]:
            note("case: EQUAL -- the record ends on the method's answer")
        else:
            note("case: LOWER by %.6g -- the method discarded a point it had evaluated"
                 % (glob_["fx"] - best))
            if args.require_equal:
                ok(False, "R4: --require-equal: the record's best equals /global/fx")

    # R5
    files = rank_files(d, "anytime")
    if not files:
        note("R5: no anytime_id<N>.csv (dropped with the detail files, or no worker made a row)")
    for k in sorted(files):
        frec, probs = read_record_file(files[k])
        w = recs.get(k)
        same = (w is not None and not probs and frec["time"] == w["time"]
                and frec["n_eval"] == w["n_eval"] and frec["fx"] == w["fx"])
        ok(same, "R5: anytime_id%d.csv holds exactly worker %d's %d rows" % (k, k, rows.get(k, 0)))
        for p in probs[:3]:
            note(p)
    missing = [k for k in recs if rows[k] and k not in files]
    if files and missing:
        ok(False, "R5: a text file for every worker with a row (missing: %s)" % missing)

    # R6
    if len(workers) == 1:
        (k, w), = workers.items()
        conv = w["convergence"] or {}
        bad6 = []
        npts = 0
        for tc, fc in zip(conv.get("time", []), conv.get("fx", [])):
            if not (math.isfinite(fc) and -DBL_MAX < fc < DBL_MAX):
                continue
            npts += 1
            have = best_by_time(recs[k], tc + 0.002 + 1.2e-7 * abs(tc))
            if not have <= fc:
                bad6.append("convergence (%r, %r): the record's best by then is %r" % (tc, fc, have))
        ok(not bad6, "R6: at each of the %d convergence points the record's best by then <= the method's"
           % npts)
        for p in bad6[:5]:
            note(p)

    # R7
    if len(workers) == 1:
        (k, w), = workers.items()
        extra = 1 if refs is None else refs.get(k, 0)
        last_n = recs[k]["n_eval"][-1] if recs[k]["n_eval"] else 0
        ok(last_n <= glob_["n_eval"] + extra,
           "R7: the last n_eval (%d) <= /global/n_eval (%d) + the final refinement's re-evaluation (%d)"
           % (last_n, glob_["n_eval"], extra))

    # I1-I3
    alls = rank_files(d, "anytime_all")
    if not alls:
        note("no anytime_all_id<N>.csv: not an instrumented run (HPCOPT_ANYTIME_ALL=1), I1-I3 skipped")
        return
    total = 0
    for k in sorted(alls):
        lines, probs = read_all_file(alls[k])
        ok(not probs, "I1: anytime_all_id%d.csv is the header and %d whole lines" % (k, len(lines)))
        for p in probs[:3]:
            note(p)
        ns = sorted(x[1] for x in lines)
        ok(ns == list(range(1, len(ns) + 1)), "I1: rank %d numbers its %d evaluations 1..%d"
           % (k, len(ns), len(ns)))
        total += len(ns)
        sites = {}
        for x in lines:
            sites[x[4]] = sites.get(x[4], 0) + 1
        nrec = sum(1 for x in lines if x[3])
        note("rank %d: %d counted, %d recordable; by site %s" % (k, len(lines), nrec,
             ", ".join("%d: %d" % (s, sites[s]) for s in sorted(sites))))
        badsite = [x for x in lines if x[3] and (x[4] not in RECORDABLE_SITES or not math.isfinite(x[2]))]
        ok(not badsite, "I2: every recordable evaluation is finite and from a cost-mode site (1, 2, 6, 7, 9, 10)")
        # The running minimum, in the file's order (the lock's order, the rows' order).
        exp = {"time": [], "n_eval": [], "fx": []}
        best = DBL_MAX
        for (t, n, fx, r, s) in lines:
            if r and fx < best:
                best = fx
                exp["time"].append(t)
                exp["n_eval"].append(n)
                exp["fx"].append(fx)
        w = recs.get(k, {"time": [], "n_eval": [], "fx": []})
        same = (exp["time"] == w["time"] and exp["fx"] == w["fx"] and len(exp["n_eval"]) == len(w["n_eval"])
                and all(a >= b if args.threads != 1 else a == b for a, b in zip(w["n_eval"], exp["n_eval"])))
        ok(same, "I2: rank %d's record is the running minimum of its recordable evaluations (%d rows)"
           % (k, len(exp["fx"])))
        if not same:
            for i, (a, b) in enumerate(zip(zip(exp["time"], exp["n_eval"], exp["fx"]),
                                           zip(w["time"], w["n_eval"], w["fx"]))):
                if a != b:
                    note("first difference at row %d: expected %r, recorded %r" % (i, a, b))
                    break
            note("lengths: expected %d, recorded %d" % (len(exp["fx"]), len(w["fx"])))
        # For every T: min of the record over time <= T == best evaluation made by T.
        mism = 0
        j, rbest, ebest = 0, DBL_MAX, DBL_MAX
        rt, rf = w["time"], w["fx"]
        for (t, n, fx, r, s) in lines:
            if r:
                ebest = min(ebest, fx)
            while j < len(rt) and rt[j] <= t:
                rbest = min(rbest, rf[j])
                j += 1
            if rbest != ebest:
                mism += 1
        ok(mism == 0, "I2: at each of the %d evaluation times, min of the record so far == best evaluation"
           " so far" % len(lines))
    extra = len(workers) if refs is None else sum(refs.values())
    delta = total - glob_["n_eval"]
    ok(0 <= delta <= extra, "I3: the counted evaluations (%d) - /global/n_eval (%d) = %d, in [0, %d] "
       "(the final refinements' re-evaluations)" % (total, glob_["n_eval"], delta, extra))


def check_killed(d, args):
    files = rank_files(d, "anytime")
    if not ok(bool(files), "K1: the killed run left anytime_id<N>.csv (%s)"
              % ", ".join(os.path.basename(files[k]) for k in sorted(files))):
        return
    for k in sorted(files):
        rec, probs = read_record_file(files[k])
        ok(not probs and rec["fx"], "K1: anytime_id%d.csv is the header and %d whole rows" % (k, len(rec["fx"])))
        for p in probs[:3]:
            note(p)
        sp = shape_problems(rec, args.threads)
        ok(not sp, "K1: its rows: fx strictly decreasing, time and n_eval non-decreasing")
        for p in sp[:3]:
            note(p)
        if rec["fx"]:
            note("rank %d: %d rows, the last at %.3f s, n_eval %d, fx %r"
                 % (k, len(rec["fx"]), rec["time"][-1], rec["n_eval"][-1], rec["fx"][-1]))
        if args.prefix_of:
            full_p = os.path.join(args.prefix_of, "anytime_id%d.csv" % k)
            if os.path.exists(full_p):
                full, fp = read_record_file(full_p)
            else:
                glob_, workers = (load_h5 if os.path.exists(os.path.join(args.prefix_of, "results.h5"))
                                  else load_json)(os.path.join(args.prefix_of, "results.h5")
                                                  if os.path.exists(os.path.join(args.prefix_of, "results.h5"))
                                                  else os.path.join(args.prefix_of, "results.json"))
                full = workers[k]["anytime"]
            m = len(rec["fx"])
            pre = (list(zip(rec["n_eval"], rec["fx"])) == list(zip(full["n_eval"][:m], full["fx"][:m])))
            ok(pre and m <= len(full["fx"]),
               "K2: its (n_eval, fx) rows are the first %d of the finished run's %d" % (m, len(full["fx"])))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("rundir")
    ap.add_argument("--stdout", help="the run's stdout, for the final refinements (R7, I3)")
    ap.add_argument("--require-equal", action="store_true", help="R4: the record's best must equal /global/fx")
    ap.add_argument("--tol", type=float, default=None, help="R3: seconds past /global/totaltime allowed")
    ap.add_argument("--maxtime", type=float, default=None,
                    help="the run's <maxtime>: say how many rows are past it and the best by it")
    ap.add_argument("--threads", type=int, default=1, help="evaluating threads per rank (OMP_NUM_THREADS)")
    ap.add_argument("--source", choices=("auto", "h5", "json"), default="auto")
    ap.add_argument("--killed", action="store_true", help="a run killed before its end (K1, K2)")
    ap.add_argument("--prefix-of", help="K2: the run directory of the same run left to finish")
    args = ap.parse_args()
    if not os.path.isdir(args.rundir):
        print("usage: %s is not a directory" % args.rundir)
        return 2
    if args.killed:
        check_killed(args.rundir, args)
    else:
        check_finished(args.rundir, args)
    print("%s: check_anytime %s: %d failure(s)" % ("FAIL" if FAILS else "ok  ", args.rundir, len(FAILS)))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
