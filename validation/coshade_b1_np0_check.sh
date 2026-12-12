#!/bin/bash
# validation/coshade_b1_np0_check.sh -- acceptance check of the NP0 rule:
# COSHADE on B1 (nvar 1759, ~1.2 s per random evaluation), 12 ranks, 900 s.
# Before the revision NP0 was 31662 and no worker finished generation 1.
#   sbatch -p short -t 00:25:00 -N 1 -n 12 --mem-per-cpu=3G -J b1_np0 \
#          -o <run_folder>/slurm_%j.out --export=ALL,OUT=<run_folder> validation/coshade_b1_np0_check.sh
set -u
# ROOT: the checkout (default: where sbatch was called from); OUT: the run
# folder (required).
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:-$(pwd)}}
OUT=${OUT:?set OUT to the run folder}
mkdir -p "$OUT"
cd "$ROOT" || exit 2
export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl >/dev/null 2>&1
source env_vars_export.sh >/dev/null 2>&1
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH
unset HPCOPT_HDF5 HPCOPT_JSON
CFG=$OUT/input.xml
sed -e "s#<output>[^<]*</output>#<output> 0 </output>#" \
    -e "s#<local_search>[^<]*</local_search>#<local_search> 0 </local_search>#" \
    -e "s#<maxtime>[^<]*</maxtime>#<maxtime> 900 </maxtime>#" \
    -e "s#<vtr>[^<]*</vtr>#<vtr> -1e100 </vtr>#" \
    -e "s#<method name=\"[^\"]*\">#<method name=\"coshade\">#" \
    -e "s#<verbose>#<seed> 20260901 </seed>\n        <hdf5_output> 1 </hdf5_output>\n        <logfile> 0 </logfile>\n        <verbose>#" \
    inputs/AMIGO/TEMPLATE_B1_SACESS.xml > "$CFG"
srun -n 12 bin/paralleltestbed_CORE "$CFG" "$OUT/run/" > "$OUT/stdout.log" 2> "$OUT/stderr.log"
rc=$?
echo "rc=$rc"
LINE=$(grep -a -m1 "Collective init: t_eval" "$OUT/stdout.log")
echo "$LINE"
NP0=$(echo "$LINE" | sed 's/.*NP0=\([0-9]*\).*/\1/'); RULE=$(echo "$LINE" | sed 's/.*rule=\([0-9]\).*/\1/')
TEVAL=$(echo "$LINE" | sed 's/.*t_eval= *\([^ ]*\) s.*/\1/')
ITER=$(grep -a "AVERAGE ITERATIONS" "$OUT/stdout.log" | sed 's/.*: *//')
BEST=$(grep -a -c "Best Known Solution" "$OUT/stdout.log")
FAIL=0
[ "$rc" -eq 0 ] || { echo "FAIL: rc=$rc"; FAIL=1; }
[ "$RULE" = 2 ] || { echo "FAIL: rule=$RULE, expected 2 (time)"; FAIL=1; }
[ "${NP0:-0}" -ge 30 ] && [ "${NP0:-0}" -le 120 ] || { echo "FAIL: NP0=$NP0, expected 30..120 = 0.10*900/t_eval"; FAIL=1; }
grep -a -q "WARNING: NP0 below nvar" "$OUT/stdout.log" || { echo "FAIL: no 'NP0 below nvar' warning"; FAIL=1; }
awk -v v="${ITER:-0}" 'BEGIN{exit !(v > 1.0)}' || { echo "FAIL: AVERAGE ITERATIONS=$ITER, expected > 1"; FAIL=1; }
[ "$BEST" -ge 1 ] || { echo "FAIL: no [MASTER] Best Known Solution line"; FAIL=1; }
echo "t_eval=$TEVAL NP0=$NP0 rule=$RULE iterations=$ITER best_lines=$BEST"
echo "peak RSS per task (KB): check with: sacct -j $SLURM_JOB_ID -n -P -o JobID,MaxRSS,AveRSS  (expected < 1000000: the B1 model alone is ~690 MB per rank)"
[ "$FAIL" -eq 0 ] && echo "coshade_b1_np0_check: PASSED" || echo "coshade_b1_np0_check: FAILED"
exit $FAIL
