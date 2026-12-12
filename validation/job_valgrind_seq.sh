#!/bin/bash
#SBATCH -J valgseq
#SBATCH -p short
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem-per-cpu=8G
#SBATCH -t 00:30:00
#SBATCH -o validation/logs/valgseq_%j.out
#SBATCH -e validation/logs/valgseq_%j.err
#
# Task 6.8 -- one-route valgrind/memcheck sanity check on the sequential
# (non-ASan) gnu-seq CMake binary, on a compute node.
#
# WHY THIS BINARY. There is no Makefile gnu-seq binary in this tree; the
# sequential build used here is the CMake one from Task 8.2
# (bin/paralleltestbed_CORE_gnu-seq_cmake), pinned as bin/CORE_t68_seq before
# this job runs. It is NOT ASan-instrumented (checked with
# `nm ... | grep -c __asan` == 0) and links no libmpi (checked with `ldd`),
# so valgrind can attach cleanly -- ASan and valgrind's shadow memory both
# fight for the same instrumentation, and an MPI binary is out of scope here
# (round-7's AVX-512-in-MPI_Init note was for the MPI binary under valgrind
# 3.15, not this build).
#
# WHY ONE ROUTE. Task 6.8 is optional and scoped to one sanity route: the
# same ss_f1 edits Task 6.6 used against inputs/TEMPLATE_BBOB.xml
# (method -> ScatterSearch, solver dhc, id 1, vtr -1e10), with maxtime
# lowered to 3 s because valgrind's instrumentation slows the run by roughly
# one to two orders of magnitude; the job still gets a 30-minute wall budget.
#
# Usage: sbatch validation/job_valgrind_seq.sh
# Override with HPCOPT_VALG_BIN / HPCOPT_VALG_CFG / HPCOPT_VALG_EVID.
set -u

BIN=${HPCOPT_VALG_BIN:-bin/CORE_t68_seq}
CFG=${HPCOPT_VALG_CFG:-$LUSTRE/lib_hpcopt_runs/2026-09-14/p6/valgrind/ss_f1.xml}
EVID=${HPCOPT_VALG_EVID:-$LUSTRE/lib_hpcopt_runs/2026-09-14/p6/valgrind}

mkdir -p "$EVID/out"
LOG=$EVID/job_${SLURM_JOB_ID:-local}.log
: > "$LOG"
exec >>"$LOG" 2>&1

echo "host=$(hostname)  job=${SLURM_JOB_ID:-none}  date=$(date -Is)"
echo "pwd=$(pwd)"
echo "binary=$BIN"
echo "cfg=$CFG"

module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl valgrind/3.19.0
source env_vars_export.sh
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH

if [ ! -x "$BIN" ]; then
    echo "FATAL: no binary at $BIN"
    exit 3
fi
echo "md5=$(md5sum "$BIN" | cut -d" " -f1)"
echo "asan_symbols=$(nm "$BIN" 2>/dev/null | grep -c __asan)"
echo "links_mpi=$(ldd "$BIN" 2>/dev/null | grep -ci mpi)"
echo "valgrind=$(valgrind --version)"

T0=$SECONDS
valgrind --tool=memcheck --error-exitcode=9 --leak-check=summary \
    --log-file="$EVID/valgrind.log" \
    "$BIN" "$CFG" "$EVID/out" > "$EVID/stdout.txt" 2> "$EVID/stderr.txt"
RC=$?
echo "rc=$RC  wall=$((SECONDS-T0))s"
echo "---- valgrind.log tail ----"
tail -n 40 "$EVID/valgrind.log" 2>/dev/null
echo "---- stderr.txt tail ----"
tail -n 40 "$EVID/stderr.txt" 2>/dev/null
echo "=================================================================="
echo "DONE $(date -Is)"
