#!/bin/bash
#SBATCH -J asanb
#SBATCH -t 00:25:00
#SBATCH -n 6
#SBATCH --mem-per-cpu=6G
#SBATCH -p short
#SBATCH -o logs/asan_%A_%a.out
#SBATCH -e logs/asan_%A_%a.err
set -u
cd "$SLURM_SUBMIT_DIR"
source env_vars_export.sh
export OMPI_MCA_btl=self,tcp
export OMPI_MCA_pml=ob1
export ASAN_OPTIONS="detect_leaks=0:halt_on_error=1:abort_on_error=0:print_stacktrace=1:symbolize=1"
P=${1:-BBOB}
OUT=output/asan/${P}_$SLURM_ARRAY_TASK_ID
rm -rf "$OUT"; mkdir -p "$OUT"
srun bin/paralleltestbed_CORE_asan inputs/campaign_json/${P}_lshade.json "$OUT"
echo "exit=$?"
