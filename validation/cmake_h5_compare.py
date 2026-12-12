#!/usr/bin/env python3
"""Compare two results.h5 written by two runs that should have computed the same
thing -- e.g. the Makefile binary and the CMake binary of the same commit, which
is what task 8.3 used it for (internal note 2026-09-14-phase8-cmake).

    module load cesga/2020 python/3.10.8        # h5py lives in ~/.local for 3.10
    python3 validation/cmake_h5_compare.py <a>/results.h5 <b>/results.h5

Exit 0 when every dataset and every attribute is EXACTLY equal (numpy
array_equal, no tolerance: two runs of one binary differ only in the clock, so a
tolerance would only hide a real difference), except for the names skipped
below.

What is skipped, and why it is not a hole:

  * anything whose leaf name carries a clock -- time, cputime, clock, wall,
    elapsed. Two runs never agree on those, not even two runs of one binary.
    `maxtime` is a setting rather than a measurement and is identical in both,
    but it matches the same rule and is skipped with them.
  * `log`, the whole verbose logfile embedded in each worker group: every line
    of it is timestamped. Compare the `logfile_id*` files directly with the
    timestamps stripped instead.
  * `output_dir`, the directory the run was told to write to, which is
    different for the two runs by construction.
  * `input_file`, the path of the input the run was given (a root attribute):
    different by construction for an XML input and its JSON twin, which is
    what validation/job_json_xml_e2e.sh compares.

One table is compared in a canonical form rather than skipped:

  * a Gantt table's `State` column (`.../gantt/State`) is the timeline of a
    rank's exchange with the others, written when a send or a receipt
    happens: state 3 after an exchange, a 1 before it (on the eSS-family and
    COSHADE workers and on the master). How many exchanges a run makes before
    an answer arrives is message latency, not computation -- two runs of one
    saCeSS binary at np 2 wrote 238 and 244 rows (2026-11-26) -- so both sides
    are compared with every 3 removed and runs of one state merged. What is
    left is the local searches, each a 1 then a 2. The reasoning, and why
    nothing the exchange does reaches the computation at np 2, is in
    validation/cmake_equivalence_run.sh ("WHY THE EXCHANGE ...").

Everything else is compared, including each worker's `best/x` and the embedded
convergence/percentage tables. The report says how many datasets and
attributes were compared, so "0 compared, no differences" cannot pass for a
result.
"""
import sys, h5py, numpy as np

SKIP_TOKENS = ("time", "cputime", "clock", "wall", "elapsed")
# Not time, but not a property of the computation either: `log` is the whole
# verbose logfile, every line of which carries a timestamp (it is compared
# separately, with the timestamps stripped), `output_dir` is the directory the
# run was told to write to, and `input_file` the path of the input it was given
# -- different by construction for two binaries writing to two directories, and
# for an XML input and its JSON twin.
SKIP_EXACT = ("log", "output_dir", "input_file")

def is_time(name):
    n = name.lower().rsplit("/", 1)[-1]
    return (any(t in n for t in SKIP_TOKENS)
            or n in SKIP_EXACT
            or n.split("@")[-1] in SKIP_EXACT)

def is_gantt_state(name):
    return name.lower().endswith("gantt/state")

def gantt_canonical(v):
    """A Gantt State column without its exchange markers: 3s out, runs merged."""
    v = np.asarray(v).ravel()
    v = v[v != 3]
    if v.size == 0:
        return v
    return v[np.concatenate(([True], v[1:] != v[:-1]))]

def walk(f):
    out = {}
    def visit(name, obj):
        if isinstance(obj, h5py.Dataset):
            out[name] = obj
    f.visititems(visit)
    return out

def attrs_of(f):
    out = {}
    def visit(name, obj):
        for k, v in obj.attrs.items():
            out[name + "@" + k] = v
    out.update({"/@" + k: v for k, v in f.attrs.items()})
    f.visititems(visit)
    return out

def main(a, b):
    diffs, skipped, canon, checked = [], [], [], 0
    A, B = h5py.File(a, "r"), h5py.File(b, "r")
    da, db = walk(A), walk(B)
    if set(da) != set(db):
        diffs.append("dataset sets differ: only-A=%s only-B=%s" %
                     (sorted(set(da) - set(db)), sorted(set(db) - set(da))))
    for name in sorted(set(da) & set(db)):
        if is_time(name):
            skipped.append(name); continue
        x, y = da[name][()], db[name][()]
        xa, ya = np.asarray(x), np.asarray(y)
        if is_gantt_state(name) and xa.dtype.kind in "fiu" and ya.dtype.kind in "fiu":
            xa, ya = gantt_canonical(xa), gantt_canonical(ya)
            canon.append(name)
        if xa.shape != ya.shape:
            diffs.append("%s: shape %s vs %s" % (name, xa.shape, ya.shape)); continue
        if xa.dtype.kind in "fiu":
            # column 0 of the convergence table is the clock; compare the rest
            if name.lower().endswith("convergence") and xa.ndim == 2 and xa.shape[1] > 1:
                xa, ya = xa[:, 1:], ya[:, 1:]
                skipped.append(name + " [col 0 = clock]")
            eq = np.array_equal(xa, ya)
            if not eq:
                bad = np.argwhere(xa != ya)
                diffs.append("%s: %d of %d elements differ, first at %s: %r vs %r"
                             % (name, len(bad), xa.size, tuple(bad[0]),
                                xa[tuple(bad[0])], ya[tuple(bad[0])]))
            else:
                checked += 1
        else:
            if not np.array_equal(xa, ya):
                diffs.append("%s: non-numeric content differs" % name)
            else:
                checked += 1
    aa, ab = attrs_of(A), attrs_of(B)
    if set(aa) != set(ab):
        diffs.append("attribute sets differ: only-A=%s only-B=%s" %
                     (sorted(set(aa) - set(ab)), sorted(set(ab) - set(aa))))
    for k in sorted(set(aa) & set(ab)):
        if is_time(k):
            skipped.append(k); continue
        if not np.array_equal(np.asarray(aa[k]), np.asarray(ab[k])):
            diffs.append("attr %s: %r vs %r" % (k, aa[k], ab[k]))
        else:
            checked += 1
    print("datasets+attrs compared : %d" % checked)
    print("skipped as time-bearing : %d  (%s)" % (len(skipped), ", ".join(skipped)))
    print("Gantt State, canonical  : %d  (%s)" % (len(canon), ", ".join(canon)))
    if diffs:
        print("DIFFERENCES: %d" % len(diffs))
        for d in diffs:
            print("  " + d)
        return 1
    print("H5_IDENTICAL (everything but the time datasets/attrs)")
    return 0

if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
