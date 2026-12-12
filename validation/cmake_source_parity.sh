#!/bin/bash
#############################################################################
# cmake_source_parity.sh -- does the CMake build compile exactly the sources
# the Makefile compiles?
#############################################################################
# Phase 8 keeps the Makefile authoritative and grows a CMake build beside it.
# The first way the two can silently disagree is the source list: the Makefile
# collects most of its C with $(wildcard ...), so a file added to
# src/method_module/ joins the Makefile build the moment it is written and never
# joins the CMake build, and nothing fails -- the link just quietly misses a
# symbol, or worse, does not, because something else defines it.
#
# This script extracts both lists and diffs them.  An empty diff is the only
# acceptable result.
#
#   Makefile side: SRC, SRCCPP, SRCFORTRAN expanded by make itself (with
#                  --eval, so the Makefile is not modified and not built: -n is
#                  a dry run), plus the explicit list of src_nl2sol/Makefile.
#                  c-cmaes and the NIST objects are already inside SRC/SRCCPP.
#   CMake side:    cmake_sources.txt, written at configure time by the top-level
#                  CMakeLists.txt by reading back the SOURCES property of every
#                  target that feeds the executable, cross-checked against the
#                  compile_commands.json of the same build directory.
#
# The NIST unit-test executables are on neither side: the Makefile keeps them in
# NIST_TEST_NAMES, outside SRCCPP, and CMake keeps them out of the dump.
#
# Usage:
#   validation/cmake_source_parity.sh <cmake-build-dir> [<cmake-build-dir> ...]
#
# Exit status: 0 if every build directory matches, 1 otherwise.
#############################################################################

set -u

# Byte-wise sorting everywhere. CMake list(SORT) and python sorted() are
# byte-wise; a locale-aware sort(1) would order method_module/ after
# method_module_fortran/ and turn a clean parity into a wall of false diffs.

export LC_ALL=C

ROOT=$(cd "$(dirname "$0")/.." && pwd)
NL2SOL_DIR=src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol
BENCH=${BENCH:-CORE}

if [ $# -lt 1 ]; then
    echo "usage: $0 <cmake-build-dir> [<cmake-build-dir> ...]" >&2
    exit 2
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

#############################################################################
# Makefile side
#############################################################################
# TOOLCHAIN is taken from the .toolchain stamp when there is one: the Makefile
# refuses to parse if the stamp disagrees with the requested toolchain, and this
# script has no business caring which toolchain the objects on disk came from.
TOOLCHAIN_ARG=""
if [ -f "$ROOT/.toolchain" ]; then
    TOOLCHAIN_ARG="TOOLCHAIN=$(cat "$ROOT/.toolchain")"
fi

make -C "$ROOT" -f Makefile -n __parity_dump BENCH="$BENCH" $TOOLCHAIN_ARG \
     --eval='__parity_dump:;@echo $(SRC) $(SRCCPP) $(SRCFORTRAN)' \
     2>"$WORK/make.err" \
  | tr ' ' '\n' \
  | grep -E '\.(c|cpp|f90)$' \
  | sed 's|^\./||' \
  > "$WORK/mk.raw"

if [ ! -s "$WORK/mk.raw" ]; then
    echo "FAIL: could not expand SRC/SRCCPP/SRCFORTRAN from the Makefile" >&2
    sed 's/^/       /' "$WORK/make.err" >&2
    exit 1
fi

make -C "$ROOT/$NL2SOL_DIR" -f Makefile -n __parity_dump \
     --eval='__parity_dump:;@echo $(SRC)' \
     2>"$WORK/make_nl2sol.err" \
  | tr ' ' '\n' \
  | grep -E '\.f$' \
  | sed "s|^|$NL2SOL_DIR/|" \
  > "$WORK/mk.nl2sol"

if [ ! -s "$WORK/mk.nl2sol" ]; then
    echo "FAIL: could not expand SRC from $NL2SOL_DIR/Makefile" >&2
    sed 's/^/       /' "$WORK/make_nl2sol.err" >&2
    exit 1
fi

n_c=$(grep -c '\.c$'   "$WORK/mk.raw")
n_cpp=$(grep -c '\.cpp$' "$WORK/mk.raw")
n_f90=$(grep -c '\.f90$' "$WORK/mk.raw")
n_nl2sol=$(grep -c '\.f$' "$WORK/mk.nl2sol")

cat "$WORK/mk.raw" "$WORK/mk.nl2sol" | sort > "$WORK/makefile_sources.txt"
n_mk=$(wc -l < "$WORK/makefile_sources.txt")

echo "Makefile sources : $n_c C (SRC, c-cmaes included), $n_cpp C++ (SRCCPP, NIST included),"
echo "                   $n_f90 Fortran 90 (SRCFORTRAN), $n_nl2sol NL2SOL .f -- $n_mk total"

# A duplicate on either side is a finding of its own: the Makefile would compile
# the file twice and the linker would see two copies of every symbol in it.
dups=$(sort "$WORK/makefile_sources.txt" | uniq -d)
if [ -n "$dups" ]; then
    echo "FAIL: the Makefile lists these sources more than once:" >&2
    echo "$dups" | sed 's/^/       /' >&2
    exit 1
fi

#############################################################################
# CMake side, one build directory at a time
#############################################################################
status=0
for BDIR in "$@"; do
    echo
    echo "=== $BDIR"

    if [ ! -f "$BDIR/cmake_sources.txt" ]; then
        echo "FAIL: $BDIR/cmake_sources.txt is missing -- configure that directory first" >&2
        status=1
        continue
    fi

    sed 's|^\./||' "$BDIR/cmake_sources.txt" | grep -v '^$' | sort > "$WORK/cm.txt"
    n_cm=$(wc -l < "$WORK/cm.txt")
    echo "CMake sources    : $n_cm total"

    if diff -u "$WORK/makefile_sources.txt" "$WORK/cm.txt" > "$WORK/diff.txt"; then
        echo "PASS: source lists are identical ($n_mk sources)"
    else
        echo "FAIL: source lists differ (- Makefile only, + CMake only)"
        grep -E '^[-+][^-+]' "$WORK/diff.txt" | sed 's/^/       /'
        status=1
    fi

    # Cross-check: the dump is written from the SOURCES property of the
    # targets, compile_commands.json is written by the generator from what will
    # actually be compiled.  They can only disagree if a target was added to the
    # build and not to the dump loop in CMakeLists.txt.
    if [ -f "$BDIR/compile_commands.json" ] && command -v python3 >/dev/null 2>&1; then
        python3 - "$BDIR/compile_commands.json" "$ROOT" > "$WORK/cc.txt" <<'PYEOF'
import json, os, sys
db, root = sys.argv[1], os.path.realpath(sys.argv[2])
out = set()
for e in json.load(open(db)):
    f = e["file"]
    if not os.path.isabs(f):
        f = os.path.join(e.get("directory", ""), f)
    f = os.path.relpath(os.path.realpath(f), root)
    # Translation units that belong to a HELPER target rather than to the
    # executable. They are on neither side of the comparison by construction --
    # the Makefile keeps them out of SRC/SRCCPP/SRCFORTRAN and CMakeLists.txt
    # keeps them out of the dump loop -- but the generator still writes them
    # into compile_commands.json, so they have to be filtered here or this
    # cross-check reports them as "CMake only" forever.
    #   benchmarks/nist/test/   the ten nist_test_* executables and test_capi
    #   validation/             test_nist_bench.c, the nist_test_bench target
    #   benchmarks/nist/tools/  nist_info.c, the bin/nist_info target
    # nist_test_bench also RECOMPILES benchmarks/nist/nist_bench.c and
    # src/method_module/ls_gn.c, which are executable sources and are in the
    # dump; `out` is a set, so their second entry collapses onto the first.
    if (f.startswith("benchmarks/nist/test/")
            or f.startswith("benchmarks/nist/tools/")
            or f.startswith("validation/")):
        continue
    out.add(f)
for f in sorted(out):
    print(f)
PYEOF
        if diff -u "$WORK/cm.txt" "$WORK/cc.txt" > "$WORK/diff_cc.txt"; then
            echo "PASS: compile_commands.json agrees with the dump"
        else
            echo "FAIL: compile_commands.json disagrees with cmake_sources.txt"
            echo "      (- dump only, + compile_commands.json only)"
            grep -E '^[-+][^-+]' "$WORK/diff_cc.txt" | sed 's/^/       /'
            status=1
        fi
    else
        echo "SKIP: compile_commands.json cross-check (file or python3 absent)"
    fi
done

echo
if [ $status -eq 0 ]; then
    echo "cmake_source_parity: OK"
else
    echo "cmake_source_parity: MISMATCH"
fi
exit $status
