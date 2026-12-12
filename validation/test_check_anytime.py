#!/usr/bin/env python3
"""validation/test_check_anytime.py -- block 1at: check_anytime.py against run directories made up here.

    usage:  python3 test_check_anytime.py

check_anytime.py is what the integration runs of the anytime record are judged by (internal note 2026-10-20-anytime-trace-design), and a checker that passes
everything proves nothing. So each case below is a run directory written by hand -- results.json (and
results.h5 when h5py is there), the text files, a stdout -- that is right, or wrong in exactly one way,
and the case says which verdict the checker must give and which check must be the one that fails.

The good run, one rank, nine counted evaluations:

    n  time  fx    recordable  site                       record row
    1  0.5   5     1           1 global phase             (0.5, 1, 5)
    2  0.7   6     1           1 worse
    3  1.0   3     1           1                          (1.0, 3, 3)
    4  1.2   nan   0           3 NL2SOL probe, count only
    5  1.3   2.5   0           4 residuals: not the cost
    6  1.5   inf   0           1 a failed evaluation
    7  2.0   1     1           2 dhc                      (2.0, 7, 1)
    8  2.1   1     1           1 a tie
    9  2.2   4     1           6 NLopt, worse

/global: fx 1, n_eval 9, totaltime 2.5; the convergence curve (1.0, 3), (2.4, 1).
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CHECK = os.path.join(HERE, "check_anytime.py")
FAILS = []


def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        FAILS.append(what)


ALL = [(0.5, 1, "5", 1, 1), (0.7, 2, "6", 1, 1), (1.0, 3, "3", 1, 1), (1.2, 4, "nan", 0, 3),
       (1.3, 5, "2.5", 0, 4), (1.5, 6, "inf", 0, 1), (2.0, 7, "1", 1, 2), (2.1, 8, "1", 1, 1),
       (2.2, 9, "4", 1, 6)]
REC = {"time": [0.5, 1.0, 2.0], "n_eval": [1, 3, 7], "fx": [5.0, 3.0, 1.0]}


def run_dir(root, name, rec=REC, gfx=1.0, gn=9, total=2.5, conv=((1.0, 3.0), (2.4, 1.0)),
            text=True, text_rows=None, all_lines=ALL, stdout="", json_only=True, no_record=False):
    d = os.path.join(root, name)
    os.makedirs(d)
    w = {"idp": 0, "is_master": 0,
         "convergence": {"time": [c[0] for c in conv], "fx": [c[1] for c in conv],
                         "n_eval": [0] * len(conv)}}
    if not no_record:
        w["anytime"] = rec
    j = {"format": "hpcopt-results/1", "run": {}, "num_workers": 1, "workers": [w],
         "global": {"fx": gfx, "n_eval": gn, "totaltime": total, "time": total}}
    with open(os.path.join(d, "results.json"), "w") as fh:
        json.dump(j, fh)
    if text:
        rows = text_rows if text_rows is not None else list(zip(rec["time"], rec["n_eval"], rec["fx"]))
        with open(os.path.join(d, "anytime_id0.csv"), "w") as fh:
            fh.write("time,n_eval,fx\n")
            for t, n, f in rows:
                fh.write("%.17g,%d,%.17g\n" % (t, n, f))
    if all_lines is not None:
        with open(os.path.join(d, "anytime_all_id0.csv"), "w") as fh:
            fh.write("time,n_eval,fx,recordable,site\n")
            for t, n, f, r, s in all_lines:
                fh.write("%.17g,%d,%s,%d,%d\n" % (t, n, f, r, s))
    with open(os.path.join(d, "stdout"), "w") as fh:
        fh.write(stdout)
    if not json_only:
        import h5py
        with h5py.File(os.path.join(d, "results.h5"), "w") as f:
            g = f.create_group("global")
            g["fx"] = gfx
            g["n_eval"] = gn
            g["totaltime"] = total
            wg = f.create_group("worker_0")
            wg.attrs["idp"] = 0
            wg.attrs["is_master"] = 0
            c = wg.create_group("convergence")
            c["time"] = [x[0] for x in conv]
            c["fx"] = [x[1] for x in conv]
            if not no_record:
                a = wg.create_group("anytime")
                a["time"] = rec["time"]
                a["n_eval"] = rec["n_eval"]
                a["fx"] = rec["fx"]
    return d


def check(d, *extra, source="json"):
    args = [sys.executable, CHECK, d] + list(extra)
    if "--killed" not in extra:
        args += ["--source", source, "--stdout", os.path.join(d, "stdout")]
    p = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout


def expect(name, d, rc_want, fail_tag=None, *extra, source="json"):
    rc, out = check(d, *extra, source=source)
    fails = [l for l in out.splitlines() if l.startswith("FAIL: ") and "check_anytime" not in l]
    good = (rc == rc_want)
    if fail_tag is None:
        good = good and not fails
    else:
        good = good and bool(fails) and all(l.startswith("FAIL: " + fail_tag) for l in fails)
    ok(good, "%s: rc %d (want %d)%s" % (name, rc, rc_want,
                                        "" if fail_tag is None else ", only %s fails" % fail_tag))
    if not good:
        for l in out.splitlines():
            print("      | " + l)
    return out


def main():
    if not os.path.exists(CHECK):
        ok(False, "check_anytime.py is next to this test")
        return 1
    root = tempfile.mkdtemp(prefix="tca_")
    try:
        out = expect("the good run", run_dir(root, "good"), 0)
        ok("case: EQUAL" in out, "the good run is the EQUAL case of R4")
        ok("I2: at each of the 9 evaluation times" in out, "the prefix-minimum property is checked at all 9")
        try:
            import h5py  # noqa: F401
            expect("the good run, read from results.h5", run_dir(root, "good_h5", json_only=False), 0,
                   None, source="h5")
            expect("no record in results.h5 (the starting point)",
                   run_dir(root, "none_h5", json_only=False, no_record=True, text=False, all_lines=None),
                   1, "R1", source="h5")
        except ImportError:
            print("      (no h5py: the results.h5 reader is not exercised here)")
        expect("no record (the starting point's binary)",
               run_dir(root, "none", no_record=True, text=False, all_lines=None), 1, "R1")
        bad = dict(REC, fx=[5.0, 6.0, 1.0])
        expect("fx goes up", run_dir(root, "up", rec=bad, conv=((2.4, 1.0),), text=False, all_lines=None), 1,
               "R2")
        bad = dict(REC, n_eval=[1, 3, 3])
        expect("n_eval repeats with one thread", run_dir(root, "rep", rec=bad, text=False, all_lines=None), 1,
               "R2")
        expect("n_eval repeats with --threads 2 is fine",
               run_dir(root, "rep2", rec=bad, text=False, all_lines=None), 0, None, "--threads", "2")
        bad = dict(REC, time=[0.5, 1.0, 2.6])
        expect("a row after totaltime",
               run_dir(root, "late", rec=bad, conv=((1.0, 3.0),), text=False, all_lines=None), 1, "R3")
        bad = dict(REC, time=[-0.1, 1.0, 2.0])
        expect("a row before the origin", run_dir(root, "early", rec=bad, text=False, all_lines=None), 1, "R3")
        expect("the method's answer is below the record",
               run_dir(root, "miss", gfx=0.5, conv=((1.0, 3.0),), text=False, all_lines=None), 1, "R4")
        out = expect("the record below the method's answer",
                     run_dir(root, "lower", gfx=2.0, conv=((1.0, 3.0),), all_lines=None), 0)
        ok("case: LOWER" in out, "... is the LOWER case of R4")
        expect("... and --require-equal refuses it",
               run_dir(root, "lower2", gfx=2.0, conv=((1.0, 3.0),), all_lines=None), 1, "R4",
               "--require-equal")
        expect("the text file is not the merged record",
               run_dir(root, "text", text_rows=[(0.5, 1, 5.0), (1.0, 3, 3.0)], all_lines=None), 1, "R5")
        expect("the method knew a value before the record had it",
               run_dir(root, "conv", conv=((1.0, 2.0), (2.4, 1.0)), all_lines=None), 1, "R6")
        expect("the record counts more than the method and no final refinement ran",
               run_dir(root, "count", gn=5, all_lines=None), 1, "R7")
        expect("... unless the final refinement ran: one more is its re-evaluation",
               run_dir(root, "count2", gn=6, all_lines=None,
                       stdout="[SLAVE ID=  0] Final local refinement with  : dhc\n"), 0)
        gap = [x for x in ALL if x[1] != 5]
        expect("an evaluation missing from the instrumented file", run_dir(root, "gap", all_lines=gap), 1, "I")
        extra = ALL[:3] + [(1.1, 4, "2", 1, 1)] + [(t, n + 1, f, r, s) for (t, n, f, r, s) in ALL[3:]]
        expect("an improvement the record does not have", run_dir(root, "missed", gn=10, all_lines=extra), 1,
               "I2")
        wrong = [x if x[1] != 5 else (1.3, 5, "2.5", 1, 4) for x in ALL]
        expect("a residual evaluation marked recordable", run_dir(root, "site", all_lines=wrong), 1, "I2")
        # fides' callback (site 7) evaluates a trial point's cost alone, in the global phase's mode, since
        # 194b16f: such a row is recordable, and a run with one passes I2
        fides = [x if x[1] != 9 else (2.2, 9, "4", 1, 7) for x in ALL]
        expect("a fides trial point's cost, recordable at site 7", run_dir(root, "fides", all_lines=fides), 0)
        # fidesc's cost-only evaluation (site 10, fidesc_eval_cost) is recordable too. A site outside
        # anytime.h's 1..10 (11, 0) is not a line of the file at all, recordable or not: I1 refuses it
        # (and the counts it leaves behind fail with it, so the tag is the I family)
        fidesc = [x if x[1] != 9 else (2.2, 9, "4", 1, 10) for x in ALL]
        expect("a fidesc trial point's cost, recordable at site 10", run_dir(root, "fidesc", all_lines=fidesc), 0)
        site11 = [x if x[1] != 9 else (2.2, 9, "4", 1, 11) for x in ALL]
        out11 = expect("a recordable row from site 11", run_dir(root, "site11", all_lines=site11), 1, "I")
        ok("FAIL: I1" in out11, "... and I1 is among the failures (the line is refused)")
        site11n = [x if x[1] != 4 else (1.2, 4, "nan", 0, 11) for x in ALL]
        out11n = expect("a count-only row from site 11", run_dir(root, "site11n", all_lines=site11n), 1, "I")
        ok("FAIL: I1" in out11n, "... and I1 is among the failures (the line is refused)")
        site0n = [x if x[1] != 4 else (1.2, 4, "nan", 0, 0) for x in ALL]
        out0n = expect("a count-only row from site 0", run_dir(root, "site0n", all_lines=site0n), 1, "I")
        ok("FAIL: I1" in out0n, "... and I1 is among the failures (the line is refused)")
        expect("the counts differ from /global/n_eval", run_dir(root, "i3", gn=7, all_lines=ALL), 1, "I3")
        # A killed run: the text file only.
        k = os.path.join(root, "killed")
        os.makedirs(k)
        with open(os.path.join(k, "anytime_id0.csv"), "w") as fh:
            fh.write("time,n_eval,fx\n0.5,1,5\n1,3,3\n")
        expect("a killed run's file", k, 0, None, "--killed", "--prefix-of", os.path.join(root, "good"))
        k2 = os.path.join(root, "killed2")
        os.makedirs(k2)
        with open(os.path.join(k2, "anytime_id0.csv"), "w") as fh:
            fh.write("time,n_eval,fx\n0.5,1,5\n1,3,3")
        expect("a killed run's file ending in half a line", k2, 1, "K1", "--killed")
        k3 = os.path.join(root, "killed3")
        os.makedirs(k3)
        with open(os.path.join(k3, "anytime_id0.csv"), "w") as fh:
            fh.write("time,n_eval,fx\n0.5,1,5\n1,4,3\n")
        expect("a killed run whose rows are not the finished run's", k3, 1, "K2", "--killed", "--prefix-of",
               os.path.join(root, "good"))
        k4 = os.path.join(root, "killed4")
        os.makedirs(k4)
        expect("a killed run that left no file", k4, 1, "K1", "--killed")
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print("%s: test_check_anytime: %d failed" % ("FAIL" if FAILS else "ok  ", len(FAILS)))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
