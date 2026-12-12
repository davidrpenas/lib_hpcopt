#!/usr/bin/env python3
"""Does a run directory hold exactly what one version of the output layer writes?

    check_output_manifest.py RUNDIR --version head --method saCeSS --nproc 3
        [--detail 1] [--hdf5 0] [--json 0] [--logfile 1] [--verbose 0]
        [--maxtime T] [--stdout FILE] [--sample N] [--suite] [--local-solvers S]

Checks the file set (inside the directory and next to it), every CSV header and
row, every logfile line, the structure of the .m plots, and -- for head -- the
shape of results.h5/results.json and, with --stdout, every stdout line and the
order of the banners. --maxtime T says the run was time-bounded at T: the extra
maxtime row then counts as a defect. --suite: RUNDIR is the base of a sweep and
every p<fn>/run<NN> below it is checked. --sample N reads only the first and
last N rows/lines of each file (the 2024 corpus). Exit 0 iff no problem.
"""
import argparse
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from manifest import rules  # noqa: E402


def check_run(rundir, a):
    probs = []
    rundir = rundir.rstrip("/")
    inside, sibling = rules.expected_files(a.version, a.method, a.nproc, a.detail, a.hdf5, a.json,
                                           a.logfile, a.verbose)
    present = set(os.listdir(rundir))
    probs += ["missing %s" % n for n in sorted(set(inside) - present)]
    probs += ["unexpected %s" % n for n in sorted(present - set(inside))]
    for suffix in sibling:
        if not os.path.exists(rundir + suffix):
            probs.append("missing %s (next to the run directory)" % os.path.basename(rundir + suffix))
    # only the master methods write a plot next to the run directory
    for suffix in (".m",):
        if suffix not in sibling and os.path.exists(rundir + suffix):
            probs.append("unexpected %s (next to the run directory)" % os.path.basename(rundir + suffix))
    maxtime = a.maxtime if a.version == "head" else None
    for name, kind in sorted(inside.items()):
        p = os.path.join(rundir, name)
        if not os.path.exists(p):
            continue
        if kind in rules.CSV_HEADERS or kind in ("empty", "anytime"):
            found = rules.csv_problems(p, kind, a.sample, maxtime)
        elif kind == "logfile":
            found = rules.lines_problems(p, rules.log_matcher(a.version), "logfile", a.sample)
        elif kind.endswith("_m"):
            found = rules.m_problems(kind, open(p, encoding="latin-1").read())
        elif kind == "h5":
            found = rules.h5_problems(p, a.method, a.nproc, a.logfile, maxtime, a.local_solvers)
        else:
            found = rules.json_problems(p, a.method, a.nproc, a.logfile, maxtime, a.local_solvers)
        probs += ["%s: %s" % (name, x) for x in found]
    for suffix, kind in sorted(sibling.items()):
        p = rundir + suffix
        if os.path.exists(p):
            probs += ["%s: %s" % (os.path.basename(p), x)
                      for x in rules.m_problems(kind, open(p, encoding="latin-1").read())]
    return probs


def check_stdout(path, version, nruns):
    probs = rules.lines_problems(path, rules.stdout_matcher(version), "stdout (output.c or method)")
    if version != "head":
        return probs
    import re
    lines = open(path, encoding="latin-1").read().split("\n")
    k = 0
    for line in lines:
        if k < len(rules.STDOUT_ANCHORS_HEAD) and re.match(rules.STDOUT_ANCHORS_HEAD[k], line):
            k += 1
    if k < len(rules.STDOUT_ANCHORS_HEAD):
        probs.append("the banner line %r is missing or out of order" % rules.STDOUT_ANCHORS_HEAD[k])
    nf = sum(1 for l in lines if re.match(r"^f-\d+ DIM \d+ fbest: ", l))
    if nf != nruns:
        probs.append("%d f- result lines, expected %d" % (nf, nruns))
    return probs


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("rundir")
    ap.add_argument("--version", required=True, choices=rules.VERSIONS)
    ap.add_argument("--method", required=True, choices=rules.MPI_METHODS + rules.SEQ_METHODS)
    ap.add_argument("--nproc", type=int, required=True)
    for opt, dflt in (("detail", 1), ("hdf5", 0), ("json", 0), ("logfile", 1), ("verbose", 0)):
        ap.add_argument("--" + opt, type=int, default=dflt)
    ap.add_argument("--maxtime", type=float, default=None)
    ap.add_argument("--stdout", default=None)
    ap.add_argument("--sample", type=int, default=0)
    ap.add_argument("--suite", action="store_true")
    # the roulette pair the run's input gave, as the parser stores it ("a,b"),
    # or "" for a fixed <solver>; every merged file present must carry it
    ap.add_argument("--local-solvers", default=None)
    a = ap.parse_args(argv)
    if a.suite:
        dirs = sorted(d for d in glob.glob(os.path.join(a.rundir, "p*", "run*")) if os.path.isdir(d))
    else:
        dirs = [a.rundir]
    if not dirs:
        print("FAIL: %s: no run directory to check" % a.rundir)
        return 1
    bad = 0
    for d in dirs:
        probs = check_run(d, a)
        for p in probs:
            print("FAIL: %s: %s" % (d, p))
        bad += bool(probs)
    if a.stdout:
        probs = check_stdout(a.stdout, a.version, len(dirs))
        for p in probs:
            print("FAIL: %s: %s" % (a.stdout, p))
        bad += bool(probs)
    print("%s: %d run director%s checked against the %s rules of %s, %d with problems"
          % ("ok  " if not bad else "FAIL", len(dirs), "y" if len(dirs) == 1 else "ies",
             a.version, a.method, bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
