#!/bin/bash
#SBATCH -J dbgcosh
#SBATCH -t 00:08:00
#SBATCH -n 6
#SBATCH --mem-per-cpu=3G
#SBATCH -p short
#SBATCH -o logs/dbg_coshade_%j.out
#SBATCH -e logs/dbg_coshade_%j.err
set -u
cd "$SLURM_SUBMIT_DIR"
source env_vars_export.sh
OUT=output/dbg/BBOB_lshade
mkdir -p "$OUT"
echo "[$(date)] start dbg coshade BBOB"
srun bin/paralleltestbed_CORE_dbg inputs/campaign_json/BBOB_lshade.json "$OUT"
echo "[$(date)] exit=$?"
