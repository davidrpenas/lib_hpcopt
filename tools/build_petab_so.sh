#!/bin/bash
# A private lib_cell_cycle_petab_bench.so with THIS checkout's PEtab glue.
#
# usage: tools/build_petab_so.sh <out_dir> [<built_source_dir>]
#   -> <out_dir>/lib_cell_cycle_petab_bench.so, <out_dir>/sources.md5, <out_dir>/build.log
#
# Why it exists. benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin/lib_cell_cycle_petab_bench.so is, in
# every checkout, a symlink into ONE shared build (the vendored Makefile of lib_cell_cycle_petab/source, with parPE,
# AMICI and the five PEtab models built by CMake next to it), so a change to this repository's PEtab glue changes
# nothing a run sees until somebody relinks that copy -- and relinking it in place changes every worktree and
# every running campaign at once. This script redoes the shared library's own link, the Makefile's $(PROG) rule in
# its order (GNU make 4.3 sorts $(wildcard)), into a directory of the caller's choosing, with two objects compiled
# from THIS checkout:
#   * PEtab_PL_v4_0_0_estimate_noise_cost_function.cpp (the v4.0.0 glue), with the compiler and the flags.make of
#     the model's CMake build, replacing that one member in a private copy of the v4 model archive;
#   * parpe_benchmarks.c (the variants' constants), with the Makefile's C rule.
# Every other object and archive -- the nested lib_hpcopt objects, the Fortran objects, the four v3 model archives,
# parPE, AMICI, SUNDIALS, SuiteSparse, gsl -- is READ from <built_source_dir>, which is not written to. It defaults
# to the directory the checkout's symlinked library lives in. A run loads the result from a working directory
# whose benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin/lib_cell_cycle_petab_bench.so is a link to it.
#
# Checked (negative-cost programme 2026-10-23): built from 769ea2f's two sources, the library reproduces the
# deployed one's cost, residuals, adjoint gradient and Jacobian BIT FOR BIT on the five variants
# (validation/petab_sigma_residuals.py compare); the bytes differ only where the object records its build path.
set -euo pipefail
OUT=${1:?usage: tools/build_petab_so.sh <out_dir> [<built_source_dir>]}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
CHECKOUT=$(cd "$(dirname "$0")/.." && pwd)
REL=benchmarks/systemsBiology/lib_cell_cycle_petab/source
SRCD=${2:-$(dirname "$(dirname "$(readlink -f "$CHECKOUT/$REL/bin/lib_cell_cycle_petab_bench.so")")")}
CFREL=benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise/model/PEtab_PL_v4_0_0_estimate_noise_cost_function.cpp
PBREL=benchmarks/systemsBiology/parPE/parpe_benchmarks.c
MD=$SRCD/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise/build/model
FM=$MD/CMakeFiles/PEtab_PL_v4_0_0_estimate_noise.dir/flags.make
[ -f "$FM" ] || { echo "no model build under $SRCD (missing $FM)"; exit 1; }
CXX=$(sed -n 's/^# compile CXX with //p' "$FM")
MEMBER=PEtab_PL_v4_0_0_estimate_noise_cost_function.cpp.o
exec > "$OUT/build.log" 2>&1
echo "== $(date -Is) build_petab_so on $(hostname): checkout $CHECKOUT, built tree $SRCD, compiler $CXX"
( cd "$CHECKOUT/$REL" && md5sum "$CFREL" "$PBREL" ) | tee "$OUT/sources.md5"

# 1. The v4.0.0 glue, where its #include "../../parpe_eval_modes.h" resolves to this checkout's header.
rm -rf "$OUT/tree"; mkdir -p "$OUT/tree/parPE/v4/model"
cp "$CHECKOUT/$REL/benchmarks/systemsBiology/parPE/parpe_eval_modes.h" "$OUT/tree/parPE/"
cp "$CHECKOUT/$REL/$CFREL" "$OUT/tree/parPE/v4/model/"
DEF=$(sed -n 's/^CXX_DEFINES = //p' "$FM"); INCS=$(sed -n 's/^CXX_INCLUDES = //p' "$FM")
FL=$(sed -n 's/^CXX_FLAGS = //p' "$FM")
( cd "$OUT" && eval "$CXX $DEF $INCS $FL -c $OUT/tree/parPE/v4/model/$(basename $CFREL) -o $OUT/$MEMBER" )
cp "$MD/libPEtab_PL_v4_0_0_estimate_noise.a" "$OUT/"
( cd "$OUT" && ar r libPEtab_PL_v4_0_0_estimate_noise.a "$MEMBER" )

# 2. parpe_benchmarks.c, the Makefile's %.o: %.c rule (its model headers and defines).
PINC=""
for v in PEtab_PL_v3_0_0:PEtab_PL_v3_0_0 PEtab_PL_v3_0_1:PEtab_PL_v3_0_1 PEtab_PL_v3_1_0:PEtab_PL_v3_1_0 \
         PEtab_PL_v3_2_0:PEtab_PL_v3_2_0 PEtab_PL_v4_0_0:PEtab_PL_v4_0_0_estimate_noise; do
    PINC="$PINC -I$SRCD/benchmarks/systemsBiology/parPE/parpe_${v#*:}/model -D${v%%:*}"
done
gcc -c "$CHECKOUT/$REL/$PBREL" -o "$OUT/parpe_benchmarks.o" -I"$SRCD/benchmarks/systemsBiology/parPE" $PINC \
    -O3 -cpp -DGNU -fPIC

# 3. The link: the Makefile's $(PROG) rule.
OBJ=""
for g in "benchmarks/bbob/*.c" "benchmarks/customized/*.c" "benchmarks/systemsBiology/*.c" \
         "benchmarks/systemsBiology/others/*.c" "src/input_module/input_module.c" "src/output/*.c" \
         "src/structure_data/*.c" "src/method_module/*.c" "src/method_module/DE/*.c" "src/method_module/eSS/*.c" \
         "src/*.c" "benchmarks/systemsBiology/parPE/*.c"; do
    for c in $(cd "$SRCD" && ls -d $g 2>/dev/null | LC_ALL=C sort); do
        o=${c%.c}.o
        if [ "$o" = benchmarks/systemsBiology/parPE/parpe_benchmarks.o ]; then OBJ="$OBJ $OUT/parpe_benchmarks.o"
        else OBJ="$OBJ $SRCD/$o"; fi
    done
done
FOBJ=""
for f in scattersearchtypes common_functions funcevalinterface qsort_mod outputhdf5 localsolvers/dhc/dhc \
         localsolvers/misqp/misqp_interface localsolvers/localsolver scattersearchfunctions \
         localsolvers/localsolverinterfacec parallelscattersearchfunctions scattersearch cess sacess hyper sacde \
         acessdist essm; do
    [ -f "$SRCD/src/method_module_fortran/eSS/$f.f90" ] && FOBJ="$FOBJ $SRCD/src/method_module_fortran/eSS/$f.o"
done
PPE=$SRCD/../parPE
SUN=$PPE/deps/AMICI/ThirdParty/sundials/build/lib64
SS=$PPE/deps/AMICI/ThirdParty/SuiteSparse
PH=/opt/cesga/2020/software/Compiler/gcccore/system/hdf5/1.12.1
STATIC=""
for v in PEtab_PL_v3_0_0 PEtab_PL_v3_0_1 PEtab_PL_v3_1_0 PEtab_PL_v3_2_0; do
    STATIC="$STATIC $SRCD/benchmarks/systemsBiology/parPE/parpe_$v/build/model/lib$v.a"
done
STATIC="$STATIC $OUT/libPEtab_PL_v4_0_0_estimate_noise.a
 $PPE/build/libparpe.a $PPE/build/src/parpeamici/libparpeamici.a $PPE/build/src/parpeloadbalancer/libparpeloadbalancer.a
 $PPE/build/src/parpeoptimization/libparpeoptimization.a $PPE/build/src/parpecommon/libparpecommon.a
 $PPE/deps/AMICI/build/libamici.a"
for s in nvecserial generic sunlinsolband sunlinsoldense sunlinsolklu sunlinsolpcg sunlinsolspbcgs sunlinsolspfgmr \
         sunlinsolspgmr sunlinsolsptfqmr sunmatrixband sunmatrixdense sunmatrixsparse sunnonlinsolfixedpoint \
         sunnonlinsolnewton cvodes idas; do
    STATIC="$STATIC $SUN/libsundials_$s.a"
done
STATIC="$STATIC $SS/KLU/Lib/libklu.a $SS/COLAMD/Lib/libcolamd.a $SS/BTF/Lib/libbtf.a $SS/AMD/Lib/libamd.a
 $SS/SuiteSparse_config/libsuitesparseconfig.a $SRCD/lib/gsl-1.14/lib/libgsl.a"
DYN="/opt/cesga/2020/software/Compiler/gcccore/system/boost/1.68.0/lib64/libboost_serialization.so.1.68.0
 $PPE/ThirdParty/Ipopt-releases-3.13.3/install/lib/libipopt.so
 $PH/lib/libhdf5_cpp.so $PH/lib/libhdf5_hl_cpp.so $PH/lib/libhdf5_hl.so $PH/lib/libhdf5.so
 /opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.1.1_ft3/lib64/libmpi.so"
for f in $OBJ $FOBJ $STATIC $DYN; do [ -e "$f" ] || { echo "MISSING $f"; exit 1; }; done
echo "objects: $(echo $OBJ | wc -w) C, $(echo $FOBJ | wc -w) Fortran"
gcc -shared -fPIC -o "$OUT/lib_cell_cycle_petab_bench.so" $OBJ $FOBJ \
    -Wl,--allow-multiple-definition -Wl,--whole-archive $STATIC -Wl,--no-whole-archive $DYN \
    -L"$SRCD/lib/misqp/gnu" -L"$SRCD/lib/libxml2/lib" -lxml2 -L"$SRCD/lib/gsl-1.14/lib" -lgsl -fPIC \
    -lsz -lstdc++ -lpthread -lrt -lgfortran -lm -ldl -lz -lstdc++ -lgfortran
rm -rf "$OUT/tree" "$OUT/$MEMBER" "$OUT/parpe_benchmarks.o" "$OUT/libPEtab_PL_v4_0_0_estimate_noise.a"
md5sum "$OUT/lib_cell_cycle_petab_bench.so"
echo "BUILD_PETAB_DONE"
