#!/usr/bin/env python3
"""The head replayer replays noevaluablepointabort_ as the run did.

    test_replay_abort.py <replay_head_seq>

A run in which no point of the initial population could be evaluated ends in
noevaluablepointabort_ (delta D20): it prints the RESULT lines from this rank's
counters, ERROR[48] on stderr, and exits 48. No BBOB fixture ends that way, so
the replay of that path is checked on a synthetic trace: the call, the context
it reads (failevals) and the value it takes from the budget guard (a V record).
"""
import os
import shutil
import subprocess
import sys
import tempfile

FAILS = []


def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        FAILS.append(what)


TRACE = """H hpcopt-output-trace/1 0 1 /rec/root
C test.output 1
C test.output_path /rec/root
C execution.idp 0
C execution.NPROC 1
C execution.failevals 2
K noevaluablepointabort_
V ls_budget_skipped_count 3
V ls_budget_skipped_count 3
"""
# two V records: noevaluablepointabort_ reads the guard's count twice (the
# RESULT line and the REFUSED line), and the recorder writes one per read


def main(replayer):
    base = tempfile.mkdtemp()
    try:
        open(os.path.join(base, "t.rank0"), "w").write(TRACE)
        p = subprocess.run([replayer, os.path.join(base, "t"), os.path.join(base, "r")],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        out = open(os.path.join(base, "r.stdout.rank0")).read()
        err = open(os.path.join(base, "r.stderr.rank0")).read()
        notes = open(os.path.join(base, "r.notes.rank0")).read()
        ok(p.returncode == 48, "the replay ends with exit 48, as the run did (got %d)" % p.returncode)
        ok("RESULT                  : no evaluable point found (2 evaluations failed on this rank, "
           "3 refused by the time guard, none succeeded)" in out,
           "the RESULT line, from the recorded failevals and the budget guard's count")
        ok("EVALUATION FAILED (this rank) : 2" in out, "the per-rank failure count")
        ok("EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations, this rank) : 3" in out,
           "the per-rank refused count")
        ok("ERROR[48]" in err, "ERROR[48] on stderr")
        ok(not notes.strip(), "no replay note (%r)" % notes.strip()[:80])
    finally:
        shutil.rmtree(base)
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
