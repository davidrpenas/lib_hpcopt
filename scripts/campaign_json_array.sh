#!/bin/bash
# JSON-input validation campaign: {VEP,PLANG,AMIGO,BBOB,BBOBnoiseless} x {sacess,lshade}.
# Submit once per method:
#   sbatch --array=0-14 campaign_json_array.sh sacess
#   sbatch --array=0-14 campaign_json_array.sh lshade
# Array index = problem*3 + run  (5 problems x 3 runs = 15 tasks).
#SBATCH -J jcamp
#SBATCH -t 01:15:00
#SBATCH -n 6
#SBATCH --mem-per-cpu=3G
#SBATCH -o logs/jcamp_%x_%A_%a.out
#SBATCH -e logs/jcamp_%x_%A_%a.err

set -u
cd "$SLURM_SUBMIT_DIR"
source env_vars_export.sh

METHOD="${1:?usage: sbatch --array=0-14 campaign_json_array.sh <sacess|lshade>}"
PROBS=(VEP PLANG AMIGO BBOB BBOBnoiseless)
RUNS=3

idx=$SLURM_ARRAY_TASK_ID
p=$(( idx / RUNS ))
r=$(( idx % RUNS + 1 ))
PROB=${PROBS[$p]}

JSON="inputs/campaign_json/${PROB}_${METHOD}.json"
# The public snapshot of this repository has no PLANG run configurations.
if [ "$PROB" = PLANG ] && [ ! -f "$JSON" ]; then
    if [ "${HPCOPT_SUITE_REQUIRE_ALL:-0}" = 1 ]; then
        echo "FAIL: PLANG problems not in this tree ($JSON is missing), and HPCOPT_SUITE_REQUIRE_ALL=1"
        exit 1
    fi
    echo "SKIP: PLANG problems not in this tree ($JSON is missing)"
    [ -n "${HPCOPT_SUITE_SKIPS:-}" ] && echo "part PLANG problems" >> "$HPCOPT_SUITE_SKIPS"
    exit 0
fi
OUT="output/campaign_json/${PROB}_${METHOD}/run_$(printf %02d "$r")"
mkdir -p "$OUT"

echo "[$(date)] task=$idx problem=$PROB method=$METHOD run=$r json=$JSON out=$OUT"
srun bin/paralleltestbed_CORE "$JSON" "$OUT"
rc=$?
echo "[$(date)] task=$idx exit=$rc"
exit $rc
