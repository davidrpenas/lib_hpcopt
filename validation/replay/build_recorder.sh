#!/bin/bash
# Links a RECORDING copy of the CORE binary: the objects of an existing CMake
# build of this tree, plus trace_record.o, with -Wl,--wrap for every __wrap_
# defined in trace_record.c. The wrap list is read from the compiled object, so a
# wrapper added there is linked here without a second list to keep in step. Never
# writes into the worktree.
#   build_recorder.sh <cmake build dir> <output binary>
# Run in the binary environment, after `make paralleltestbed` in that build dir.
set -u
B=${1:?cmake build dir}; OUTBIN=${2:?output binary}
HERE=$(cd "$(dirname "$0")" && pwd)
LINK=$B/CMakeFiles/paralleltestbed.dir/link.txt
FLAGS=$B/CMakeFiles/hpcopt_c.dir/flags.make
[ -f "$LINK" ] && [ -f "$FLAGS" ] || { echo "FATAL: $B is not a built CMake tree of this project"; exit 2; }
# the C compiler of that build (mpicc for the MPI one), not the link driver:
# CMake may link a mixed C/Fortran program with the Fortran driver
CC=$(sed -n 's/^CMAKE_C_COMPILER:[A-Z]*=//p' "$B/CMakeCache.txt")
[ -n "$CC" ] || { echo "FATAL: no CMAKE_C_COMPILER in $B/CMakeCache.txt"; exit 2; }
DEFS=$(sed -n 's/^C_DEFINES = //p' "$FLAGS")
INCS=$(sed -n 's/^C_INCLUDES = //p' "$FLAGS")
CFL=$(sed -n 's/^C_FLAGS = //p' "$FLAGS")
# The struct layout the recorder reads must be the library's: same -D and -I.
eval "$CC $CFL $DEFS $INCS -I\"$HERE\" -c \"$HERE/trace_record.c\" -o \"$B/trace_record.o\"" || exit 1
# the wrappers this variant DEFINES (the MPI-only one is absent from a
# sequential build), read from the object, not grepped from the source
WRAPS=$(nm "$B/trace_record.o" | awk '$2 == "T" && $3 ~ /^__wrap_./ { sub(/^__wrap_/, "", $3); printf "-Wl,--wrap=%s ", $3 }')
[ -n "$WRAPS" ] || { echo "FATAL: trace_record.o defines no __wrap_ function"; exit 1; }
ORIG=$(grep -o -- '-o [^ ]*' "$LINK" | head -1 | cut -c4-)
CMD=$(sed "s#-o $ORIG#-o $OUTBIN#" "$LINK")
( cd "$B" && eval "$CMD $WRAPS $B/trace_record.o" ) || exit 1
echo "recorder: $OUTBIN ($(nm "$OUTBIN" | grep -c ' T __wrap_') wrappers, md5 $(md5sum "$OUTBIN" | cut -d' ' -f1))"
