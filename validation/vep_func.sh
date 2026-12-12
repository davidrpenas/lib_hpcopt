#!/bin/bash
#SBATCH -J vepfunc
#SBATCH -t 00:12:00
#SBATCH -n 6
#SBATCH --mem-per-cpu=4G
#SBATCH -p short
#SBATCH --array=0-1%2
#SBATCH -o validation/vep_func/logs/%x_%A_%a.out
#SBATCH -e validation/vep_func/logs/%x_%A_%a.err
# The -o/-e directory must exist before sbatch: Slurm creates the file, not
# the directory (mkdir -p it; the run outputs are gitignored).
source env_vars_export.sh
cd "$SLURM_SUBMIT_DIR"
TAGS=(dhc lbfgs)
T=${TAGS[$SLURM_ARRAY_TASK_ID]}
OUT="validation/vep_func/out/${T}"
mkdir -p "$OUT"
srun bin/paralleltestbed_CORE "validation/vep_func/vep_p1_${T}.xml" "$OUT"
