#!/usr/bin/env python3
"""Layer 1g: the MERGED output of a real multi-rank run.

    usage:  python3 test_output_merge.py <directory>

Walks <directory> for every run directory that holds a results.json and checks
what the merge is supposed to have produced. It is driven by the block in
run_all_tests.sh, which does the running; everything here is assertions about
files that already exist, so it needs h5py and nothing else.

WHY THIS TEST RUNS THE BINARY INSTEAD OF THE WRITER
---------------------------------------------------
Block 1v already drives the JSON part writer through a unit test, and it can,
because a part is written by one process out of a buffer. The merge is not that
shape: it is rank 0 reading files three processes wrote, after a barrier, with
a result struct that only exists once updateresultsess_ has reduced every rank
into it. The three defects it was written to close are all defects of that
situation --

  O1  a merged file created before anything was known to go into it, so a run
      where no rank produced a part left an 888-byte file that looks like a
      result;
  O2  a merge that unlinked every part_id*.h5 in the directory, including the
      ones it had skipped;
  O3  a per-run reset that freed four of the five paths it allocates,

-- and none of them is reachable from a single-process unit test. So the run is
the fixture.

WHAT IS ASSERTED
----------------
  * results.json parses, and carries format / run / global / num_workers /
    workers;
  * one worker entry per rank, spliced in with its own idp;
  * global.fx is the best of the workers' bests;
  * the run block says what was actually run (method, seed, nproc, dim, ...);
  * results.h5 carries THE SAME run block as root attributes and the same
    /global group, value by value -- which is the whole point of phase 5: two
    formats, one set of numbers;
  * the one documented difference between them: DBL_MAX is null in the JSON and
    the raw double in the HDF5;
  * no part_id* file survives the merge, and (with detail_output on) no CSV was
    dropped.
"""

import json
import os
import sys

FAILS = []
EQUAL_FX = []      # per run: the best anytime fx equals global.fx


def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        FAILS.append(what)


DBL_MAX = sys.float_info.max


def h5_scalar(v):
    """One attribute or scalar dataset as a plain python value.

    The bytes test comes FIRST: a fixed-length HDF5 string arrives as
    numpy.bytes_, which is a bytes subclass AND carries shape (), so indexing
    it with () -- the way a scalar dataset is read -- raises instead of
    returning the string.
    """
    if isinstance(v, (bytes, bytearray)):
        return bytes(v).decode("utf-8")
    if hasattr(v, "shape") and getattr(v, "shape", None) == ():
        v = v[()]
        if isinstance(v, (bytes, bytearray)):
            return bytes(v).decode("utf-8")
    if hasattr(v, "item"):
        try:
            return v.item()
        except (ValueError, TypeError):
            pass
    return v


def same_number(jval, hval, what, tol=0.0):
    """The JSON value and the HDF5 value of one field.

    null on the JSON side is only correct opposite a DBL_MAX / infinity / NaN
    on the HDF5 side: that is the documented difference between the formats and
    it is the only one allowed.
    """
    if jval is None:
        ok(isinstance(hval, float)
           and (hval != hval or abs(hval) >= DBL_MAX),
           "%s: null in the JSON <-> DBL_MAX in the HDF5 (%r)" % (what, hval))
        return
    if isinstance(jval, float) or isinstance(hval, float):
        ok(abs(float(jval) - float(hval)) <= tol,
           "%s: %r == %r in both formats" % (what, jval, hval))
    else:
        ok(jval == hval, "%s: %r == %r in both formats" % (what, jval, hval))


def check_run_dir(d, nproc):
    tag = os.path.basename(os.path.dirname(d)) + "/" + os.path.basename(d)

    with open(os.path.join(d, "results.json"), "rb") as fh:
        raw = fh.read()
    try:
        res = json.loads(raw.decode("utf-8"))
    except Exception as exc:                      # noqa: BLE001
        ok(False, "%s: results.json parses (%s)" % (tag, exc))
        return
    ok(True, "%s: results.json parses (%d bytes)" % (tag, len(raw)))

    ok(res.get("format") == "hpcopt-results/1",
       "%s: format is hpcopt-results/1" % tag)

    workers = res.get("workers")
    ok(isinstance(workers, list), "%s: workers is a list" % tag)
    if not isinstance(workers, list):
        return
    ok(res.get("num_workers") == nproc,
       "%s: num_workers == %d" % (tag, nproc))
    ok(len(workers) == res.get("num_workers"),
       "%s: workers has exactly num_workers entries" % tag)
    ok([w.get("idp") for w in workers] == list(range(nproc)),
       "%s: workers[i].idp == 0..%d, in order" % (tag, nproc - 1))
    ok(workers[0].get("is_master") == 1
       and all(w.get("is_master") == 0 for w in workers[1:]),
       "%s: rank 0 is the master and nobody else is" % tag)
    # the parts are spliced in whole: a worker still carries everything the
    # part had, not a summary of it
    ok(all(set(["run", "convergence", "best", "csv", "log"]) <= set(w)
           for w in workers),
       "%s: every worker keeps the whole part (run/convergence/best/csv/log)" % tag)

    run = res.get("run", {})
    glob = res.get("global", {})

    # THE ANYTIME RECORD (src/output/anytime.c): every part carries one, the
    # master's empty (a saCeSS master evaluates nothing), each a strictly
    # decreasing fx with non-decreasing time and n_eval from the rank's own
    # start. Across the ranks the record cannot be worse than the run's answer:
    # global.fx is a point some rank evaluated. It can be better when the method
    # discards a point it evaluated (a local result whose re-evaluation the
    # run-time guard refused), so equality is counted, not required.
    recs = [w.get("anytime") for w in workers]
    ok(all(isinstance(a, dict) and len(a.get("time", [])) == len(a.get("n_eval", []))
           == len(a.get("fx", [])) for a in recs),
       "%s: every worker carries an anytime record of three equal-length arrays" % tag)
    if all(isinstance(a, dict) for a in recs):
        ok(not recs[0]["fx"], "%s: the master's record is empty" % tag)
        mono = True
        for a in recs:
            fx, t, ne = a["fx"], a["time"], a["n_eval"]
            for i in range(1, len(fx)):
                if not (fx[i] < fx[i - 1] and t[i] >= t[i - 1] and ne[i] >= ne[i - 1]):
                    mono = False
            if t and (t[0] < 0.0 or t[-1] > glob.get("totaltime", 0.0) + 0.05):
                mono = False
        ok(mono, "%s: fx strictly decreasing, time and n_eval non-decreasing, times "
                 "within [0, totaltime]" % tag)
        lasts = [a["fx"][-1] for a in recs if a["fx"]]
        if glob.get("fx") is not None and lasts:
            ok(min(lasts) <= glob["fx"],
               "%s: the best of the records (%.17g) is no worse than global.fx (%.17g)%s"
               % (tag, min(lasts), glob["fx"], ", equal" if min(lasts) == glob["fx"] else ""))
            EQUAL_FX.append(min(lasts) == glob["fx"])

    ok(run.get("method") == "saCeSS", "%s: run.method is saCeSS" % tag)
    ok("seed" in run and isinstance(run["seed"], int),
       "%s: run.seed is present, as an integer" % tag)
    ok(run.get("nproc") == nproc, "%s: run.nproc == %d" % (tag, nproc))
    ok(isinstance(run.get("local_solver"), str) and run["local_solver"],
       "%s: run.local_solver names a solver (%r)" % (tag, run.get("local_solver")))
    # A fixed <solver> run has no roulette pair: the parser leaves "" in
    # local_options.local_solvers when <local_solvers> is absent, and the run
    # block reports that "", not a missing key. The pair of a roulette run is
    # checked on the coshade runs of blocks 1cc and 1cd and on block 1om's two
    # roulettes.
    ok(run.get("local_solvers") == "",
       "%s: run.local_solvers is \"\" for a fixed <solver> (%r)" % (tag, run.get("local_solvers")))
    # Against the parts rather than against a constant: the input this runs on
    # is the shipped bbob_validate.xml with four edits, and pinning its dim here
    # would make this test fail the day that file legitimately changes. What
    # must hold whatever the input says is that the run block and the parts
    # describe the SAME run.
    ok(all(w.get("run", {}).get("dim") == run.get("dim") for w in workers),
       "%s: run.dim (%r) is the dim every part reports" % (tag, run.get("dim")))
    for key in ("benchmark_type", "VTR", "VTR_default", "max_eval",
                "maxtime", "n_run"):
        ok(all(w.get("run", {}).get(key) == run.get(key) for w in workers),
           "%s: run.%s agrees with every part" % (tag, key))
    ok(isinstance(run.get("input_file"), str) and run["input_file"].endswith(".xml"),
       "%s: run.input_file names the input" % tag)
    ok(run.get("translation") in (0, 1), "%s: run.translation is a flag" % tag)
    ok(run.get("log_scale") in (0, 1), "%s: run.log_scale is a flag" % tag)
    # saCeSS never runs the log variant (ERROR[66]), so the flag is 0 -- and present.
    ok(run.get("log_search") == 0, "%s: run.log_search is 0 (%r)" % (tag, run.get("log_search")))

    # The run's answer against the ranks' own. A rank that never improved has a
    # null best, and must not be counted as one that found nothing.
    bests = [w["best"]["fx"] for w in workers if w.get("best", {}).get("fx") is not None]
    if glob.get("fx") is None:
        ok(not bests,
           "%s: a null global.fx only with no rank reporting a best" % tag)
    else:
        ok(bool(bests), "%s: at least one rank reports a best" % tag)
        if bests:
            ok(abs(glob["fx"] - min(bests)) <= 1e-12,
               "%s: global.fx == min over the ranks (%.17g vs %.17g)"
               % (tag, glob["fx"], min(bests)))
    ok(isinstance(glob.get("n_eval"), int) and glob["n_eval"] > 0,
       "%s: global.n_eval is a positive integer" % tag)
    ok(isinstance(glob.get("fail_evals"), int),
       "%s: global.fail_evals is an integer" % tag)
    ok(isinstance(glob.get("x"), list) and len(glob["x"]) == run.get("dim"),
       "%s: global.x has dim entries" % tag)
    # The vector the run answers with is in the PROBLEM's space, like every
    # part's best.x: every point a search holds is natural, so nothing is
    # converted on the way to the output. If the two ever diverged, the rank
    # that owns the global best would be the first to show it.
    # The owner is the ARGMIN, not "a rank whose best is within a tolerance of
    # the global". Three ranks of a cooperative run land on the same optimum to
    # the last few bits, so on a benchmark whose optimum is at -455 a tolerance
    # of 1e-12 matches all three and picks the wrong one -- which is a defect in
    # the test, not in the merge, and it took two of twenty-four runs to say so.
    having = [w for w in workers if w.get("best", {}).get("fx") is not None]
    if having and glob.get("fx") is not None:
        owner = min(having, key=lambda w: w["best"]["fx"])
        if isinstance(owner["best"].get("x"), list) \
                and isinstance(glob.get("x"), list):
            ok(all(abs(a - b) <= 1e-9
                   for a, b in zip(owner["best"]["x"], glob["x"])),
               "%s: global.x is the vector of the rank that owns the best" % tag)

    # ---- and the same run, in HDF5 --------------------------------------
    h5path = os.path.join(d, "results.h5")
    if not os.path.isfile(h5path):
        ok(False, "%s: results.h5 is there too" % tag)
        return
    import h5py

    with h5py.File(h5path, "r") as f:
        attrs = dict((k, h5_scalar(v)) for k, v in f.attrs.items())
        ok(attrs.get("format") == "hpcopt-results/1",
           "%s: results.h5 root format attribute" % tag)
        ok(attrs.get("num_workers") == nproc,
           "%s: results.h5 num_workers == %d" % (tag, nproc))
        ok(sorted(k for k in f.keys() if k.startswith("worker_"))
           == sorted("worker_%d" % i for i in range(nproc)),
           "%s: one /worker_N group per rank" % tag)
        same = True
        for w in workers:
            g = "worker_%d" % w["idp"]
            a = w.get("anytime") or {}
            if g not in f or "anytime" not in f[g]:
                same = False
                continue
            for k in ("time", "n_eval", "fx"):
                if [x.item() for x in f[g]["anytime"][k][()]] != a.get(k):
                    same = False
        ok(same, "%s: /worker_N/anytime holds the JSON record, array by array" % tag)

        for key in ("benchmark_type", "method", "local_solver", "local_solvers",
                    "input_file", "output_dir"):
            jv = run.get(key)
            hv = attrs.get(key)
            ok(jv == hv or (jv is None and hv == ""),
               "%s: run.%s: %r in both formats" % (tag, key, jv))
        for key in ("dim", "n_run", "nproc", "log_scale", "log_search", "translation", "seed"):
            same_number(run.get(key), attrs.get(key), "%s: run.%s" % (tag, key))
        for key in ("VTR", "VTR_default", "max_eval", "maxtime"):
            same_number(run.get(key), attrs.get(key), "%s: run.%s" % (tag, key))

        ok("global" in f, "%s: results.h5 has a /global group" % tag)
        if "global" in f:
            g = f["global"]
            for key in ("fx", "n_eval", "time", "time_vtr",
                        "iterations", "totaltime", "fail_evals"):
                ok(key in g, "%s: /global/%s exists" % (tag, key))
                if key in g:
                    same_number(glob.get(key), h5_scalar(g[key]),
                                "%s: global.%s" % (tag, key))
            if "x" in g and isinstance(glob.get("x"), list):
                hx = list(g["x"][()])
                ok(len(hx) == len(glob["x"])
                   and all(a == b for a, b in zip(hx, glob["x"])),
                   "%s: global.x is the same vector in both formats" % tag)
            else:
                ok(False, "%s: /global/x exists" % tag)

    # ---- what the merge left on disk -------------------------------------
    leftovers = sorted(n for n in os.listdir(d) if n.startswith("part_id"))
    ok(not leftovers,
       "%s: the merge removed the parts it merged (%s)"
       % (tag, ", ".join(leftovers) if leftovers else "none left"))
    # detail_output is 1 in this input, so nothing may have been dropped
    ok(all(os.path.isfile(os.path.join(d, "logfile_id%d" % i))
           for i in range(nproc)),
       "%s: with detail_output on, the logfiles are still there" % tag)
    # and the record's flushed text file, one per rank that made a row, holding
    # the same rows (%.17g both sides, so exactly the same doubles)
    good = True
    for w in workers:
        a = w.get("anytime") or {}
        p = os.path.join(d, "anytime_id%d.csv" % w["idp"])
        if not a.get("fx"):
            good = good and not os.path.exists(p)
            continue
        if not os.path.isfile(p):
            good = False
            continue
        lines = open(p).read().split("\n")
        rows = [l.split(",") for l in lines[1:] if l]
        good = good and lines[0] == "time,n_eval,fx" \
            and [float(r[0]) for r in rows] == a["time"] \
            and [int(r[1]) for r in rows] == a["n_eval"] \
            and [float(r[2]) for r in rows] == a["fx"]
    ok(good, "%s: anytime_id<N>.csv is there for every rank with a row, with the same rows" % tag)


def main(argv):
    if len(argv) != 2:
        print("usage: test_output_merge.py <directory>")
        return 2
    root = argv[1]
    nproc = 3

    run_dirs = []
    for dirpath, _dirnames, filenames in os.walk(root):
        if "results.json" in filenames:
            run_dirs.append(dirpath)
    run_dirs.sort()

    if not run_dirs:
        print("FAIL: no results.json anywhere under %s" % root)
        return 1

    # More than one, on purpose: the per-run reset (defect O3) and the merge of
    # run N+1 only exist when a process does more than one run.
    ok(len(run_dirs) >= 2,
       "the sweep produced %d merged runs in one process" % len(run_dirs))

    for d in run_dirs:
        check_run_dir(d, nproc)

    print("      (the best anytime fx equals global.fx in %d of %d runs; in the others the"
          % (sum(EQUAL_FX), len(EQUAL_FX)))
    print("       record holds a point the method evaluated and did not keep)")
    print()
    if FAILS:
        print("%d assertion(s) failed:" % len(FAILS))
        for w in FAILS:
            print("   - " + w)
        return 1
    print("all %d run directories check out" % len(run_dirs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
