#!/usr/bin/env python3
"""Block 1cd: a COSHADE suite run (n_run 2 over the 24 noiseless BBOB functions).
usage: test_coshade_suite.py <run.log> <out dir> <expected solves>
Every solve must go through the collective phase and the master's summary, none
may print an ERROR or a COSHADE WARNING, and every solve must leave a results.h5."""
import os
import re
import sys

log, outdir, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
text = open(log, errors="replace").read()
fails = []


def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        fails.append(what)


ok(len(re.findall(r"^Collective init: ", text, flags=re.M)) == n, "one collective-init line per solve (%d)" % n)
ok(len(re.findall(r"COSHADE master: received=", text)) == n, "one master summary per solve (%d)" % n)
ok(not re.search(r"^ERROR", text, flags=re.M), "no ERROR line")
ok("WARNING: COSHADE" not in text, "no COSHADE warning (mirror mismatch etc.)")
ok("MPI_ERR" not in text, "no MPI error")
h5 = [os.path.join(d, f) for d, _, fs in os.walk(outdir) for f in fs if f == "results.h5"]
ok(len(h5) == n, "one results.h5 per solve (%d found)" % len(h5))
if fails:
    print("test_coshade_suite: FAILED", len(fails))
    sys.exit(1)
print("test_coshade_suite: PASSED (0 failures)")
