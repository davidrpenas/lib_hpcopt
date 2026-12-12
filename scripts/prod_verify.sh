#!/bin/bash
#SBATCH -J prodver
#SBATCH -t 00:12:00
#SBATCH -n 6
#SBATCH --mem-per-cpu=3G
#SBATCH -p short
#SBATCH -o logs/prodver_%x_%A_%a.out
#SBATCH -e logs/prodver_%x_%A_%a.err
set -u
cd "$SLURM_SUBMIT_DIR"
source env_vars_export.sh
METHS=(lshade sacess)
M=${METHS[$SLURM_ARRAY_TASK_ID]}
OUT=output/prodver/BBOB_${M}
rm -rf "$OUT"; mkdir -p "$OUT"
echo "[$(date)] start prod verify BBOB $M"
srun bin/paralleltestbed_CORE inputs/campaign_json/BBOB_${M}.json "$OUT"
echo "[$(date)] BBOB $M exit=$?"
