#!/bin/bash
#SBATCH -J amigofunc2
#SBATCH -t 00:12:00
#SBATCH -n 6
#SBATCH --mem-per-cpu=3G
#SBATCH -p short
#SBATCH --array=0-11%12
#SBATCH -o validation/amigo_func/logs2/%x_%A_%a.out
#SBATCH -e validation/amigo_func/logs2/%x_%A_%a.err
# The -o/-e directory must exist before sbatch: Slurm creates the file, not
# the directory (mkdir -p it; the run outputs are gitignored).
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
export LD_LIBRARY_PATH="/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH"
cd "$SLURM_SUBMIT_DIR"
# 0-3 dhc, 4-7 nl2sol, 8-11 lbfgs
I=$SLURM_ARRAY_TASK_ID
if   [ $I -lt 4 ]; then T=dhc
elif [ $I -lt 8 ]; then T=nl2sol
else T=lbfgs; fi
OUT="validation/amigo_func/out2/${T}_${I}"
mkdir -p "$OUT"
srun bin/paralleltestbed_CORE "validation/amigo_func/amigo_b2_${T}.xml" "$OUT"
