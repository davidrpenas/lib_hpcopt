#!/bin/bash
# Out-of-tree build of libAMIGObench.so from THIS checkout's sources.
#
# usage: tools/build_amigo_so.sh <out_dir>
#   -> <out_dir>/libAMIGObench.so, <out_dir>/sources.md5, <out_dir>/build.log
#
# Why it exists. benchmarks/systemsBiology/biopredynbench-main/source/bin/libAMIGObench.so
# is not built by the repository's Makefile or CMake: in every checkout it is a
# symlink into ONE shared copy, built in place by the vendored Makefile of
# biopredynbench-main/source. So a change to the AMIGO sources (the CVODES
# sensitivities of simulate_amigo_model.c, the integrator settings of
# input_AMIGO.c) changes nothing a run sees until somebody rebuilds that copy,
# and rebuilding it in place changes every worktree and every running campaign
# at once. This script builds the library from the checkout it lives in into a
# directory of the caller's choosing; a binary is pointed at the result with
# HPCOPT_AMIGO_SO (src/method_module/benchmark_amigo_dl.c).
#
# What it compiles is the in-place Makefile, transcribed: the same sources in the
# same link order (that of the deployed libAMIGObench.a), the same flags, gcc,
# plus the 14 objects of B6 (BioPredyn/B6/{,util/,fly/}Makefile). Built at
# e49f45d with the gcc of cesga/2020 (10.1.0) it reproduces the deployed
# library BYTE FOR BYTE (md5 b5201abc3354248f9e45ae33bd971463), so a library
# built from a later checkout differs from the deployed one exactly by the
# source changes since (among them the unused Differential Evolution sources,
# src_de/ and DE_AMIGO_pe.c, dropped from both the Makefile and this list). The
# only departures from the Makefile: no -MMD (the
# dependency files change no object) and the objects are deleted after the
# link (inodes), unless KEEP_OBJ=1.
#
# Nothing is written into the source tree. If <out_dir>/sources.md5 matches the
# sources, the existing library is kept (several suite blocks share one build).
set -euo pipefail
OUT=${1:?usage: tools/build_amigo_so.sh <out_dir>}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
SELF=$(cd "$(dirname "$0")" && pwd)/$(basename "$0")
SRCROOT=$(cd "$(dirname "$0")/.." && pwd)/benchmarks/systemsBiology/biopredynbench-main/source
cd "$SRCROOT"
CC=${CC:-gcc}

LIBDIR=./lib
AMIGO_PATH=$LIBDIR/libAMIGO
SRCS="./benchmarks/systemsBiology/benchmark_functions_SystemBiology.c
./benchmarks/systemsBiology/BioPredyn/B1/amigoRHS_B1.c
./benchmarks/systemsBiology/BioPredyn/B2/amigoRHS_B2.c
./benchmarks/systemsBiology/BioPredyn/B3/amigoRHS_B3.c
./benchmarks/systemsBiology/BioPredyn/B4/amigoRHS_B4.c
./benchmarks/systemsBiology/BioPredyn/B5/amigoRHS_B5.c
./benchmarks/systemsBiology/others/3-step_pathway/amigoRHS_3step.c
./benchmarks/systemsBiology/others/circadian/amigoRHS_CIRCADIAN.c
./benchmarks/systemsBiology/others/Nfkb/amigoRHS_NFKB.c
./src/input_AMIGO.c
./src/setup_benchmarks.c"
for f in cvodea cvodea_io cvodes_band cvodes_bandpre cvodes_bbdpre cvodes cvodes_dense cvodes_diag \
         cvodes_direct cvodes_io cvodes_lapack cvodes_spbcgs cvodes_spgmr cvodes_spils cvodes_sptfqmr \
         fnvector_serial nvector_serial sundials_band sundials_dense sundials_direct sundials_iterative \
         sundials_math sundials_nvector sundials_spbcgs sundials_spgmr sundials_sptfqmr; do
  SRCS="$SRCS
$AMIGO_PATH/src/src_cvodes/$f.c"
done
for f in AMIGO_model AMIGO_model_stats AMIGO_pe AMIGO_problem simulate_amigo_model; do
  SRCS="$SRCS
$AMIGO_PATH/src/src_amigo/$f.c"
done
SRCS="$SRCS
$AMIGO_PATH/src/src_julia/libAMIGO.c
$AMIGO_PATH/src/src_SRES/ESES.c
$AMIGO_PATH/src/src_SRES/ESSRSort.c
$AMIGO_PATH/src/src_SRES/sharefunc.c
$AMIGO_PATH/src/src_SRES/sres_AMIGO_pe.c"
B6=./benchmarks/systemsBiology/BioPredyn/B6

# Every source and header the library is made of, and this script: the cache key.
SUM=$( { echo "$SRCS" | xargs md5sum; \
         find ./include ./benchmarks/systemsBiology "$AMIGO_PATH/include" -name '*.h' -print0 | sort -z | xargs -0 md5sum; \
         find "$B6/util" "$B6/fly" "$B6" -maxdepth 1 -name '*.c' -print0 | sort -z | xargs -0 md5sum; \
         md5sum < "$SELF"; $CC --version | head -1; } | md5sum | cut -c1-32 )
if [ -f "$OUT/libAMIGObench.so" ] && [ "$(cat "$OUT/sources.md5" 2>/dev/null)" = "$SUM" ]; then
  echo "$OUT/libAMIGObench.so is up to date ($SUM)"
  exit 0
fi
rm -f "$OUT/libAMIGObench.so" "$OUT/sources.md5"

# The flags of biopredynbench-main/source/Makefile. LIBS carries -Dnullptr=0 and
# -DEXPORT and is on the compile line in the Makefile's %.o rule, so it is here.
CFLAGS="-O3 -cpp -DGNU -fPIC"
CLIBS="-lstdc++ -lpthread -lrt -lgfortran -cpp -lm -ldl -lz"
INC="-I$LIBDIR/hdf5-1.8.12/include \
-I./benchmarks/systemsBiology/BioPredyn/B1/ -I./benchmarks/systemsBiology/BioPredyn/B6/fly/ \
-I./benchmarks/systemsBiology/BioPredyn/B6/util/ -I./benchmarks/systemsBiology/BioPredyn/B6/ \
-I./benchmarks/systemsBiology/BioPredyn/B5/ -I./benchmarks/systemsBiology/BioPredyn/B4/ \
-I./benchmarks/systemsBiology/BioPredyn/B3/ -I./benchmarks/systemsBiology/BioPredyn/B2/ \
-I./benchmarks/systemsBiology/others/circadian/ -I./benchmarks/systemsBiology/others/Nfkb/ \
-I./benchmarks/systemsBiology/others/3-step_pathway/ -I./benchmarks/systemsBiology/ \
-I$AMIGO_PATH/include/include_cvodes/ -I$AMIGO_PATH/include/include_amigo/ \
-I$AMIGO_PATH/include/include_SRES/ -I./include/ \
-I$LIBDIR/gsl-1.14 -I$LIBDIR/gsl-1.14/include"
LIBS="-L$LIBDIR/hdf5-1.8.12/lib -lhdf5 -Wl,-rpath,$LIBDIR/hdf5-1.8.12/lib \
-L$LIBDIR/BLAS -lblas -Dnullptr=0 -Wl,-rpath,$LIBDIR/BLAS \
-L$LIBDIR/gsl-1.14/lib -lgsl -DEXPORT -L$AMIGO_PATH/lib"

O=$OUT/obj
rm -rf "$O"
mkdir -p "$O/b6"
{
  echo "source $SRCROOT  key $SUM  $($CC --version | head -1)"
  OBJS=""
  for s in $SRCS; do
    o=$O/$(basename "${s%.c}").o
    # shellcheck disable=SC2086
    $CC -c "$s" -o "$o" $LIBS $INC $CLIBS $CFLAGS
    OBJS="$OBJS $o"
  done
  # B6: B6/Makefile with the CFLAGS the Makefile above exports, then util/ and fly/.
  # Absolute include paths and '-I.' as there (TRUNKDIR is B6's absolute path).
  B6A=$(cd "$B6" && pwd)
  B6INC="-I$B6A/lib64/gsl-1.14/include -I. -I$B6A/util -I/compiler/include -I$B6A/lib64/sundials-2.5.0/include -I$B6A/fly"
  B6CF="$CFLAGS $B6INC"
  VFLAGS="-DUSR=${USER:-} -DMACHINE=${HOST:-} -DCOMPILER=$CC -DFLAGS=optimized -DVERS=10.0"
  GSLL=-L$B6A/lib64/gsl-1.14/lib
  # shellcheck disable=SC2086
  (cd "$B6A/util" \
   && $CC $GSLL $B6CF -fPIC -c ioTools.c -o "$O/b6/ioTools.o" \
   && $CC $GSLL $B6CF -fPIC -c mathLib.c -o "$O/b6/mathLib.o" \
   && $CC $GSLL $B6INC $B6CF -fPIC -c error.c -o "$O/b6/error.o" \
   && $CC $GSLL $B6INC $B6CF -fPIC -c global.c -o "$O/b6/global.o")
  # shellcheck disable=SC2086
  (cd "$B6A/fly" \
   && for f in fly_io integrate maternal savestate score solvers translate; do
        $CC $B6CF -c -o "$O/b6/$f.o" $f.c || exit 1
      done \
   && $CC -c $B6CF $VFLAGS fly_sa.c -o "$O/b6/fly_sa.o" \
   && $CC -c $B6CF zygotic.c -o "$O/b6/zygotic.o")
  # shellcheck disable=SC2086
  (cd "$B6A" && $CC -c $B6CF -fPIC $VFLAGS ggn.c -o "$O/b6/ggn.o")
  for b in error global ioTools mathLib fly_io fly_sa integrate maternal savestate score solvers translate zygotic ggn; do
    OBJS="$OBJS $O/b6/$b.o"
  done
  # shellcheck disable=SC2086
  $CC -shared -o "$OUT/libAMIGObench.so" $OBJS $INC
} > "$OUT/build.log" 2>&1 || { echo "FAIL: build of libAMIGObench.so, see $OUT/build.log"; tail -20 "$OUT/build.log"; exit 1; }
[ "${KEEP_OBJ:-0}" = 1 ] || rm -rf "$O"
echo "$SUM" > "$OUT/sources.md5"
echo "built $OUT/libAMIGObench.so  md5 $(md5sum < "$OUT/libAMIGObench.so" | cut -c1-32)"
