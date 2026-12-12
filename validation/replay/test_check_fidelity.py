#!/usr/bin/env python3
"""check_fidelity.py must hold stdout both ways.

A replay that misses a line output.c printed in the real run means the
recorder misses an entry point (or the replayer a call), so that line would
be invisible to the b2/head comparison and to the digests. Every real stdout
line that comes out of a head output.c format -- and is not also one the
methods print (manifest/method_lines.py) -- must be in the replay, as many
times as in the real run.
"""
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FAILS = []


def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        FAILS.append(what)


BANNER = "    Solver version : saCeSS - SELF-ADAPTED ASYNCHONOUS COOPERATIVE eSS"
EVALS = "TOTAL EVALUATIONS       : 1000"
METHOD = " LPSR: population reduced from 180 to 120"
REAL = "\n".join(["", BANNER, METHOD, "", EVALS, ""])


def case(replay_stdout, real_stdout=REAL):
    base = tempfile.mkdtemp()
    try:
        real = os.path.join(base, "real", "out")
        rep = os.path.join(base, "rep", "out")
        for d in (real, rep):
            os.makedirs(d)
            open(os.path.join(d, "gantt_id0.csv"), "w").write("Time,State\n0.5,1\n")
        open(os.path.join(base, "real.stdout"), "w").write(real_stdout)
        open(rep + ".stdout.rank0", "w").write(replay_stdout)
        open(rep + ".notes.rank0", "w").write("")
        p = subprocess.run([sys.executable, os.path.join(HERE, "check_fidelity.py"), real, rep,
                            os.path.join(base, "real.stdout")],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        return p.returncode, p.stdout
    finally:
        shutil.rmtree(base)


rc, out = case("\n".join(["", BANNER, "", EVALS, ""]))
ok(rc == 0, "a replay holding every output.c line of the real stdout passes (%s)" % out.strip().splitlines()[-1:])
rc, out = case("\n".join(["", BANNER, ""]))
ok(rc == 1 and "TOTAL EVALUATIONS" in out,
   "a real output.c line missing from the replay fails, and is named")
rc, out = case("\n".join(["", BANNER, "", EVALS, ""]), REAL + EVALS + "\n")
ok(rc == 1 and "TOTAL EVALUATIONS" in out, "lines are counted: printed twice, replayed once fails")
rc, out = case("\n".join(["", BANNER, "", EVALS, ""]), REAL.replace(METHOD, METHOD + "\n" + METHOD))
ok(rc == 0, "a method-side line (method_lines.py) is not the replay's to reproduce")
sys.exit(1 if FAILS else 0)
