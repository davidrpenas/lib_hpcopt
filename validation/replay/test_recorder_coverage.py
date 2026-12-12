#!/usr/bin/env python3
"""The recorder wraps every function of output.c that the rest of the build calls.

    test_recorder_coverage.py <cmake build dir> [<trace_record.o>]
    test_recorder_coverage.py <worktree root> <trace_record.o>

The entry points are read from the objects, not from a list: every global
function output.c.o defines that another object of the build leaves undefined
(the methods, main_file.c, the drivers) is a call into the output layer. Each
must be wrapped by trace_record.o (build_recorder.sh compiles it into the
build dir), or be one of NOT_RECORDED, which write nothing. A function a
branch adds to output.c and calls from a method is then either recorded, and
so replayed, or this test fails -- it cannot silently drop out of the replay.

The second form reads the objects the Makefile leaves next to the sources
(src/output/output.o and the rest of src/ and benchmarks/), which is how block
1om checks the MPI build: a sequential tree has no MPI-only entry point
(printmasterocurrencesend_ is one), and the MPI binary the gate runs is the
Makefile's. benchmarks/systemsBiology is not walked: it holds the vendored
model libraries, which the binary loads as shared objects, and its directory
links lead into other trees.
"""
import glob
import os
import subprocess
import sys

# entry points the replay does not need, and why
NOT_RECORDED = {
    "run_found_no_evaluable_point": "a predicate on the reduced result; writes nothing",
}


def symbols(obj, kind):
    out = subprocess.run(["nm", obj], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                         universal_newlines=True).stdout
    names = set()
    for line in out.splitlines():
        parts = line.split()
        if kind == "defined" and len(parts) == 3 and parts[1] in ("T", "W"):
            names.add(parts[2])
        elif kind == "undefined" and len(parts) == 2 and parts[0] == "U":
            names.add(parts[1])
    return names


def makefile_objects(root):
    """The object files of a Makefile build under the worktree root: src/ and
    benchmarks/ without benchmarks/systemsBiology, directory links not followed."""
    found = []
    for top in ("src", "benchmarks"):
        for d, subdirs, files in os.walk(os.path.join(root, top)):
            if os.path.relpath(d, root) == os.path.join("benchmarks", "systemsBiology"):
                subdirs[:] = []
                continue
            found += [os.path.join(d, f) for f in files if f.endswith(".o")]
    return found


def main(build, rec=None):
    outc = glob.glob(os.path.join(build, "**", "output.c.o"), recursive=True)
    mk = os.path.join(build, "src", "output", "output.o")
    if not outc and os.path.exists(mk):
        # a Makefile build: the objects lie next to the sources, so stale ones are
        # possible -- an output.o older than output.c says nothing about this tree
        if os.path.getmtime(mk) < os.path.getmtime(os.path.join(build, "src", "output", "output.c")):
            print("FAIL: %s is older than src/output/output.c: build the CORE binary first" % mk)
            return 1
        outc, objects = [mk], makefile_objects(build)
        if rec is None:
            print("FAIL: a Makefile tree needs the recorder object as the second argument")
            return 1
    else:
        objects = glob.glob(os.path.join(build, "**", "*.o"), recursive=True)
    if len(outc) != 1:
        print("FAIL: %d output.c.o under %s" % (len(outc), build))
        return 1
    rec = rec or os.path.join(build, "trace_record.o")
    if not os.path.exists(rec):
        print("FAIL: no recorder object %s (build_recorder.sh compiles it)" % rec)
        return 1
    others = [o for o in objects
              if os.path.abspath(o) != os.path.abspath(outc[0]) and os.path.abspath(o) != os.path.abspath(rec)]
    called = set()
    for o in others:
        called |= symbols(o, "undefined")
    entry = symbols(outc[0], "defined") & called
    wrapped = set(n[len("__wrap_"):] for n in symbols(rec, "defined") if n.startswith("__wrap_"))
    missing = sorted(entry - wrapped - set(NOT_RECORDED))
    stale = sorted(set(NOT_RECORDED) - entry)
    for n in missing:
        print("FAIL: %s is called from outside output.c and not recorded" % n)
    for n in stale:
        print("FAIL: NOT_RECORDED names %s, which nothing outside output.c calls any more" % n)
    print("%s: %d entry points of output.c, %d recorded, %d left out on purpose (%s)"
          % ("ok  " if not (missing or stale) else "FAIL", len(entry), len(entry & wrapped),
             len(set(NOT_RECORDED) & entry), ", ".join(sorted(NOT_RECORDED))))
    return 1 if (missing or stale) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None))
