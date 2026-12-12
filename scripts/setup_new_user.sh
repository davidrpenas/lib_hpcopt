#!/bin/bash
# ---------------------------------------------------------------------------
# Install a working copy of lib_hpcopt under another account from an existing,
# group-readable checkout -- the way this tree was moved between two
# accounts on 2026-07-29. A `git clone` is not enough: the vendored binary
# tree (parPE with AMICI/Ipopt/HSL, every *.a/*.so, the two benchmark
# libraries) is not in git; see README.md, "What git does not track" and
# "Components not included in the public repository".
#
# Usage, from the destination account:
#     bash scripts/setup_new_user.sh <source checkout> [<destination>]
# e.g. bash scripts/setup_new_user.sh /path/to/shared/lib_hpcopt $LUSTRE/lib_hpcopt
#
# What it does:
#   1. rsync of the source checkout minus run output and scratch
#   2. rewrite of the absolute paths that still name the SOURCE tree (the
#      parPE CMake build directories carry them; the Makefiles and shell
#      scripts have been relative since phase 9)
#   3. make clean + make BENCH=CORE (the .o/.d files embed absolute paths)
# ---------------------------------------------------------------------------
set -euo pipefail

SRC=${1:?usage: setup_new_user.sh <source checkout> [<destination>]}
DST=${2:-$LUSTRE/lib_hpcopt}
SRC=${SRC%/}

if [ ! -r "$SRC/Makefile" ]; then
    echo "ERROR: cannot read $SRC (you need to be in the group that owns it)" >&2
    exit 1
fi
if [ -e "$DST" ]; then
    echo "ERROR: $DST already exists. Remove it or pass another destination." >&2
    exit 1
fi

echo ">> 1/3  copying $SRC -> $DST"
mkdir -p "$DST"
rsync -a --info=progress2 \
    --exclude='output/' --exclude='logs/' --exclude='runs/' \
    --exclude='.bak_*' --exclude='validation/results/' \
    "$SRC/" "$DST/"

echo ">> 2/3  rewriting absolute paths that name the source tree"
grep -rl --exclude-dir=.git -- "$SRC" "$DST" \
     --include='*.sh' --include='*.cmake' --include='Makefile' --include='*.txt' 2>/dev/null \
  | while read -r f; do
        sed -i "s#$SRC#$DST#g" "$f"
        echo "   rewritten: ${f#$DST/}"
    done

echo ">> 3/3  rebuilding (the source's .o files embed its absolute paths)"
cd "$DST"
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
make clean >/dev/null 2>&1 || true
make BENCH=CORE 2>&1 | tail -5

echo
echo "DONE. Repository at: $DST"
echo "Branch: $(git -C "$DST" rev-parse --abbrev-ref HEAD)"
echo "Quick check:  cd $DST && ls -la bin/paralleltestbed_CORE && bash validation/run_all_tests.sh --only 3"
echo "NOTE: the parPE CMake build trees still point at the source's parPE until you rebuild"
echo "      them (benchmarks/systemsBiology/lib_cell_cycle_petab/source: make PARPE)."
