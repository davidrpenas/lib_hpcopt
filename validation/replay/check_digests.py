#!/usr/bin/env python3
"""The head replay of each fixture against the digests recorded when it was made.

    check_digests.py <head replay base> <traces dir> [--write]

<head replay base>/<fixture>/out is a head replay of traces/<fixture>. Every
file output.c wrote under it, the "<root>.m" next to it and the per-rank stdout
(with the root spelled <ROOT>) is hashed; the list must equal
traces/<fixture>/head.sha256. A difference means this tree's output layer
writes something else from the same calls than it did when the fixture was
recorded -- a change that needs its delta, its allowlist rule and new digests.
--write records the digests instead (record_fixtures.sh, after the fidelity check).

After a DELIBERATE change of src/output/output.c, the digests are refreshed
from the committed traces; the traces themselves stay, since the calls did not
change:
  1. build the head replayers:  bash build_replayers.sh <dir>/bin head
  2. replay every fixture, from <dir>, with a relative root:
       MPI fixture (traces/<fx>/mpi exists):
         mpirun -np <ranks> ./bin/replay_head_mpi tr/<fx>/trace head/<fx>/out
       sequential:  ./bin/replay_head_seq tr/<fx>/trace head/<fx>/out
     (tr/<fx>/trace.rank<N> are the gunzipped traces/<fx>/trace.rank<N>.gz)
  3. from <dir>:  python3 check_digests.py head <validation>/replay/traces --write
  4. add the change to validation/manifest/deltas.py (with its commit), and to
     allowlist_b2.py a rule that explains it, so that block 1or's b2/head
     comparison and its digests pass again.
A change of what is CALLED (a new or changed entry point, new context) needs
new traces instead: record_fixtures.sh records, proves and digests them anew.
"""
import glob
import hashlib
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_fidelity import normalised, ours  # noqa: E402


def digests(root):
    """sha256 of every file output.c wrote, root spelled <ROOT> (the fixtures
    are recorded with absolute roots, block 1or replays with relative ones)."""
    root = root.rstrip("/")
    out = {}
    for n in ours(os.listdir(root)):
        out[n] = hashlib.sha256(normalised(os.path.join(root, n), root)).hexdigest()
    if os.path.exists(root + ".m"):
        out["<ROOT>.m"] = hashlib.sha256(normalised(root + ".m", root)).hexdigest()
    for f in sorted(glob.glob(root + ".stdout.rank*")):
        out["<ROOT>" + f[len(root):]] = hashlib.sha256(normalised(f, root)).hexdigest()
    return out


def main(base, traces, write):
    bad = 0
    for fx in sorted(d for d in os.listdir(traces) if os.path.isdir(os.path.join(traces, d))):
        if not os.path.isdir(os.path.join(base, fx, "out")):
            print("FAIL: %s: no head replay under %s" % (fx, base))
            bad += 1
            continue
        cur = digests(os.path.join(base, fx, "out"))
        dfile = os.path.join(traces, fx, "head.sha256")
        if write:
            with open(dfile, "w") as fh:
                for n in sorted(cur):
                    fh.write("%s  %s\n" % (cur[n], n))
            print("wrote %s (%d files)" % (dfile, len(cur)))
            continue
        want = dict(reversed(l.split()) for l in open(dfile) if l.strip())
        diff = sorted(n for n in set(cur) | set(want) if cur.get(n) != want.get(n))
        print("%s: %s: %d file(s), %d differ%s" % ("ok  " if not diff else "FAIL", fx, len(want), len(diff),
                                                 (" (" + ", ".join(diff[:5]) + ")") if diff else ""))
        bad += bool(diff)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2], "--write" in sys.argv))
