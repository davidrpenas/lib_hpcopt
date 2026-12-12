#!/bin/bash
#SBATCH -J dbgall
#SBATCH -t 00:10:00
#SBATCH -n 6
#SBATCH --mem-per-cpu=3G
#SBATCH -p short
#SBATCH -o logs/dbgall_%A_%a.out
#SBATCH -e logs/dbgall_%A_%a.err
set -u
cd "$SLURM_SUBMIT_DIR"
source env_vars_export.sh
P=${1:-BBOB}
OUT=output/dbgall/${P}_lshade_$SLURM_ARRAY_TASK_ID
rm -rf "$OUT"; mkdir -p "$OUT"
srun bin/paralleltestbed_CORE_dbg inputs/campaign_json/${P}_lshade.json "$OUT"
echo "exit=$?"
