#!/bin/bash
# Validation campaign: B2/B4/B5/B6 x {sacess, lshade}, up to 5 runs each, 3h/run.
# Submit once per method:
#   sbatch --array=0-19 campaign_array.sh sacess
#   sbatch --array=0-19 campaign_array.sh lshade
# Array index = problem*5 + run  (4 problems x 5 runs = 20 tasks).
#SBATCH -J bcamp
#SBATCH -t 03:10:00
#SBATCH -n 6
#SBATCH --mem-per-cpu=3G
#SBATCH -o logs/camp_%x_%A_%a.out
#SBATCH -e logs/camp_%x_%A_%a.err

set -u
cd "$SLURM_SUBMIT_DIR"
source env_vars_export.sh

METHOD="${1:?usage: sbatch --array=0-19 campaign_array.sh <sacess|lshade>}"
PROBS=(B2 B4 B5 B6)
RUNS=5

idx=$SLURM_ARRAY_TASK_ID
p=$(( idx / RUNS ))
r=$(( idx % RUNS + 1 ))
PROB=${PROBS[$p]}

XML="inputs/campaign/${PROB}_${METHOD}.xml"
OUT="output/campaign/${PROB}_${METHOD}/run_$(printf %02d "$r")"
mkdir -p "$OUT"

echo "[$(date)] task=$idx problem=$PROB method=$METHOD run=$r xml=$XML out=$OUT"
srun bin/paralleltestbed_CORE "$XML" "$OUT"
rc=$?
echo "[$(date)] task=$idx exit=$rc"
exit $rc
