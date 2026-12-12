#!/bin/bash
#SBATCH -J derivcheck
#SBATCH -t 00:15:00
#SBATCH --ntasks=1 --cpus-per-task=2
#SBATCH --mem-per-cpu=3G
#SBATCH -p short
#SBATCH --array=0-2%3
#SBATCH -o logs/derivcheck_%A_%a.out
#SBATCH -e logs/derivcheck_%A_%a.err
# Pure-Python harness: load the same modules that make numpy/h5py/pytest work
# on the login node. Do NOT load the C hdf5 module here (it would shadow the
# self-contained hdf5 that the python h5py wheel links).
module load cesga/2020 gcc python
PROVIDERS=(rosenbrock2 sphere5 linlsq_8x4)
P=${PROVIDERS[$SLURM_ARRAY_TASK_ID]}
cd "$SLURM_SUBMIT_DIR"
python3 run_validation.py --providers "$P" --out "results/deriv/$P"
