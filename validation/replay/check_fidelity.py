#!/usr/bin/env python3
"""Replaying a trace through THIS tree's output.c must give back the real run.

    check_fidelity.py <real run dir> <head replay root> <real stdout>

Every file output.c writes (the CSVs, the logfiles, the .m plots, the
"<rundir>.m" next to the directory) must be byte-identical in the two, with
the root spelled <ROOT>. stdout is held both ways:
- every line of each replayed rank's stdout must appear, in order, in the
  real stdout (the real one also carries the methods' lines, interleaved);
- every real stdout line that comes out of a head output.c stdout format,
  and is not also a line the methods print (manifest/method_lines.py), must
  be in the replay, as many times as in the real run.
The replay notes must hold no error. Anything else means the recorder misses
a call or a context field, or the replayer feeds one wrongly -- and then a
comparison of two output layers through this replay would prove nothing.
"""
import collections
import fnmatch
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from manifest import fmtregex, method_lines, rules  # noqa: E402

OUTPUT_FILES = ("convergence_id*.csv", "gantt_id*.csv", "hyper_gantt_id*.csv", "percentage_id*.csv",
                "logfile_id*", "*.m")
NOTE_ERRORS = ("MISSING-V", "UNCONSUMED-V", "RESULT-DIFF", "UNKNOWN-KEY", "UNKNOWN-CALL", "UNMAPPED", "PARSE", "ABSENT")


def ours(names):
    return sorted(n for n in names if any(fnmatch.fnmatch(n, p) for p in OUTPUT_FILES))


def normalised(path, root):
    """The bytes of a file with its run's root spelled <ROOT>: the real run and
    the replay write under different roots, and a file that names its own
    directory must not differ for that alone."""
    return open(path, "rb").read().replace(root.encode("latin-1"), b"<ROOT>")


def output_c_lines(lines):
    """The lines of a stdout that come out of a head output.c format and match
    no method-side pattern, counted. Blank lines are left out: both the
    methods and output.c print them."""
    outc = fmtregex.LineMatcher([f for st, _fn, f in rules.load_tsv("head") if st == "stdout"])
    meth = [re.compile(p) for p in method_lines.patterns()]
    return collections.Counter(l for l in lines
                               if l.strip() and outc(l) and not any(m.match(l) for m in meth))


def main(real, rep, real_stdout):
    probs = []
    real, rep = real.rstrip("/"), rep.rstrip("/")
    rn, pn = set(ours(os.listdir(real))), set(ours(os.listdir(rep)))
    probs += ["only in the real run: %s" % n for n in sorted(rn - pn)]
    probs += ["only in the replay: %s" % n for n in sorted(pn - rn)]
    pairs = [(os.path.join(real, n), os.path.join(rep, n)) for n in sorted(rn & pn)]
    if os.path.exists(real + ".m") or os.path.exists(rep + ".m"):
        pairs.append((real + ".m", rep + ".m"))
    for a, b in pairs:
        if not os.path.exists(a) or not os.path.exists(b):
            probs.append("%s exists on one side only" % os.path.basename(b))
        elif normalised(a, real) != normalised(b, rep):
            probs.append("%s differs" % os.path.basename(b))
    real_lines = open(real_stdout, encoding="latin-1").read().replace(real, "<ROOT>").split("\n")
    replayed = []
    for f in sorted(glob.glob(rep + ".stdout.rank*")):
        lines = [l for l in open(f, encoding="latin-1").read().replace(rep, "<ROOT>").split("\n")]
        replayed += lines
        k = 0
        for l in lines:
            while k < len(real_lines) and real_lines[k] != l:
                k += 1
            if k == len(real_lines):
                probs.append("%s: %r is not in the real stdout (in order)" % (os.path.basename(f), l[:120]))
                break
            k += 1
    # the other direction: what output.c printed in the run, the replay must print
    have = collections.Counter(replayed)
    for l, n in sorted(output_c_lines(real_lines).items()):
        if have[l] < n:
            probs.append("real stdout line %r printed %d time(s), replayed %d" % (l[:120], n, have[l]))
    for f in sorted(glob.glob(rep + ".notes.rank*")):
        bad = [l.strip() for l in open(f) if l.split(" ", 1)[0] in NOTE_ERRORS]
        if bad:
            probs.append("%s: %d note(s), first %r" % (os.path.basename(f), len(bad), bad[0]))
    for p in probs:
        print("FAIL: %s" % p)
    print("%s: %s -- %d file(s) compared, %d problem(s)" % ("ok  " if not probs else "FAIL", rep, len(pairs), len(probs)))
    return 1 if probs else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3]))
