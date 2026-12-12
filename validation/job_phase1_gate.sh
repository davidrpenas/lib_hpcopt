#!/bin/bash
#SBATCH -J p1gate
#SBATCH -p short
#SBATCH -t 00:20:00
#SBATCH -N 1
#SBATCH -n 3
#SBATCH --mem-per-cpu=2G
#SBATCH --array=0-5%2
#SBATCH -o slurm_%A_%a.out
#SBATCH -e slurm_%A_%a.err
# Phase-1 MPI gate: one cooperative method per array task on the BBOB suite
# (30 functions x 2 runs x 3 s, seeded). Evidence: rc, TOTAL EVALUATIONS per
# solve, results.h5 count, no MPI errors, and (via the LD_PRELOAD probe) no
# request left unreleased at MPI_Finalize.
#
# Submitted from the root of the repository whose inputs and probe it uses:
#   cd <repo root>; GATE_BIN=<pinned binary> sbatch validation/job_phase1_gate.sh
# SLURM runs a COPY of this script, so its own path says nothing about where the
# repository is; $SLURM_SUBMIT_DIR does, and GATE_ROOT=<dir> overrides both.
set -u
METHODS=(saCeSS CeSS eSSm hyper saCDE coshade)
M=${METHODS[$SLURM_ARRAY_TASK_ID]}
ROOT=${GATE_ROOT:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}}
[ -f "$ROOT/validation/job_phase1_gate.sh" ] && [ -f "$ROOT/inputs/bbob_validate.xml" ] \
    || { echo "FATAL: $ROOT is not the repository root: submit from it, or set GATE_ROOT"; exit 2; }
BIN=${GATE_BIN:?set GATE_BIN to a pinned copy of the binary}
OUT=$LUSTRE/lib_hpcopt_runs/gate1/$M
mkdir -p "$OUT"
export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
cd "$ROOT" && source env_vars_export.sh
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH
echo "ROOT=$ROOT BIN=$BIN"
CFG=$OUT/input.xml
sed -e "s#<method name=\"[^\"]*\">#<method name=\"$M\">#" \
    -e "s#<verbose>#<seed> 12345 </seed>\n        <verbose>#" inputs/bbob_validate.xml > "$CFG"
grep -q "<seed>" "$CFG" || { echo "seed not inserted"; exit 2; }
PROBE=$ROOT/validation/mpi_request_probe.so
[ -f "$PROBE" ] || mpicc -shared -fPIC -o "$PROBE" validation/mpi_request_probe.c
srun hostname | sort | uniq -c
srun --export=ALL,LD_PRELOAD=$PROBE "$BIN" "$CFG" "$OUT/run/" > "$OUT/stdout.log" 2> "$OUT/stderr.log"
rc=$?
echo "rc=$rc"
echo "results.h5 count: $(find "$OUT/run" -name results.h5 | wc -l)"
echo "MPI errors: $(grep -c 'MPI_ERR' "$OUT/stderr.log")"
echo "probe lines: $(grep -c 'MPI-PROBE rank' "$OUT/stderr.log")"
grep 'MPI-PROBE rank' "$OUT/stderr.log"
# One "TOTAL EVALUATIONS       : <n>" per solve, printed by printresults_end
# (src/output/output.c) on stdout: it has never been a logfile line, so the
# logfile_id0 this used to read gave n=0 -- and awk's division by zero -- on
# every run since this script was written. No line at all is a failure: the
# evidence this gate exists to give is missing.
echo "TOTAL EVALUATIONS per solve (first 5, min, mean):"
grep -oE "^TOTAL EVALUATIONS *: *[0-9]+" "$OUT/stdout.log" | grep -oE "[0-9]+$" | \
    awk 'NR<=5{print} {s+=$1; n++; if(min==""||$1<min)min=$1}
         END{if (n) print "min="min" mean="s/n" n="n; else print "n=0"}'
if ! grep -qE "^TOTAL EVALUATIONS *: *[0-9]+" "$OUT/stdout.log"; then
    echo "FAIL: no TOTAL EVALUATIONS line in $OUT/stdout.log"
    [ "$rc" -eq 0 ] && rc=1
fi
exit $rc
