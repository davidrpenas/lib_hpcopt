#!/bin/bash
# The replay harnesses: trace_replay.c + one output.c + that version's line reader.
#   build_replayers.sh <outdir> [head|b2|all]      (binary environment: mpicc on PATH)
# Each version is compiled against ITS OWN headers, first on the -I list, so the
# experiment_total the replayer fills is the layout that output.c reads.
set -u
OUT=${1:?usage: build_replayers.sh <outdir> [head|b2|all]}; WHICH=${2:-all}
mkdir -p "$OUT" || exit 2
cd "$(dirname "$0")" || exit 2
T=../..
COMMON="-I$T/benchmarks/bbob -I$T/benchmarks/systemsBiology -I$T/benchmarks/customized -I$T/benchmarks/python -I$T/lib/libxml2/include/libxml2"
HINC="-I$T/include -I$T/include/method_module -I$T/include/method_module/eSS -I$T/include/input -I$T/include/structure_data -I$T/include/output -I$T/include/error -I$T/include/method_module_fortran -I$T/benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/include $COMMON"
B=baseline_b2
BINC="-I$B/include -I$B/include/method_module -I$B/include/method_module/eSS -I$B/include/input -I$B/include/structure_data -I$B/include/output -I$B/include/error -I$B/include/method_module_fortran $COMMON"
FAIL=0
if [ "$WHICH" = head ] || [ "$WHICH" = all ]; then
    gcc   -O0 -w -DREPLAY_HEAD        -o "$OUT/replay_head_seq" trace_replay.c $T/src/output/output.c $T/src/output/read_a_file_line_by_line.c $HINC -lm || FAIL=1
    mpicc -O0 -w -DREPLAY_HEAD -DMPI2 -o "$OUT/replay_head_mpi" trace_replay.c $T/src/output/output.c $T/src/output/read_a_file_line_by_line.c $HINC -lm || FAIL=1
fi
if [ "$WHICH" = b2 ] || [ "$WHICH" = all ]; then
    gcc   -O0 -w -DREPLAY_B2          -o "$OUT/replay_b2_seq" trace_replay.c $B/output.c $B/read_a_file_line_by_line.c $BINC -lm || FAIL=1
    mpicc -O0 -w -DREPLAY_B2 -DMPI2   -o "$OUT/replay_b2_mpi" trace_replay.c $B/output.c $B/read_a_file_line_by_line.c $BINC -lm || FAIL=1
fi
exit $FAIL
