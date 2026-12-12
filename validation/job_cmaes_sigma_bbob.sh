#!/bin/bash
#SBATCH -J cmsigb
#SBATCH -p short
#SBATCH -t 00:15:00
#SBATCH -N 1
#SBATCH -n 3
#SBATCH --mem-per-cpu=2G
#SBATCH --array=0-11%3
#SBATCH -o slurm_%A_%a.out
#SBATCH -e slurm_%A_%a.err
#
# BBOB control for the CMA-ES initial step rule (task 2.13, step 3).
#
# The VEP A/B answers "does a local step help on the 85-dimensional systems
# biology problem the finding came from". It does not answer "does it break the
# continuous case", and the tree's continuous reference is BBOB. So: f1
# (sphere, separable, the easiest thing there is) and f15 (Rastrigin rotated,
# multimodal, the case where a step that is too small should hurt most), dim
# 10, 60000 evaluations, three rules, two seeds.
#
# MIND THE typebench. inputs/bbob_noiseless_sacess.xml asks for
# `noiselessBBOB_suite`, which runs all 24 noiseless functions in one go and
# IGNORES <id> -- a first version of this job substituted <id> and measured the
# whole suite twice instead of f1 and f15. `noiselessBBOB` (no _suite) is the
# one that honours <id>, which is what a per-function control needs.
#
# The budget is an EVALUATION budget, not a time budget, precisely so that the
# three rules are compared at equal spend: <maxevaluation> 60000 with a
# <maxtime> well above it, and <vtr> out of reach so that no cell stops early
# on a target the others would also have hit.
#
# Submit from the repo root:  sbatch validation/job_cmaes_sigma_bbob.sh
set -u

ROOT=$LUSTRE/lib_hpcopt
BIN=${SIG_BIN:-$ROOT/bin/CORE_t213_acb38cb9}
BASE=${SIG_BASE:-$LUSTRE/lib_hpcopt_runs/2026-09-13/cmaes_sigma_bbob2}

RULE=(range4 range10 local)
FID=(1 15)
SEED=(12345 23456)
# task = rule*4 + fid*2 + seed
R=${RULE[$((SLURM_ARRAY_TASK_ID / 4))]}
F=${FID[$(( (SLURM_ARRAY_TASK_ID % 4) / 2 ))]}
S=${SEED[$((SLURM_ARRAY_TASK_ID % 2))]}
LABEL="f${F}__${R}__s${S}"

OUT=$BASE/$LABEL
rm -rf "$OUT"; mkdir -p "$OUT/run"

export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
cd "$ROOT" && source env_vars_export.sh
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH

CFG=$OUT/input.xml
sed -E "s#<typebench>[^<]*</typebench>#<typebench> noiselessBBOB </typebench>#; \
        s#<id>[^<]*</id>#<id> ${F} </id>#; \
        s#<solver>[^<]*</solver>#<solver> cmaes </solver>#; \
        s#<local_search>[^<]*</local_search>#<local_search> 1 </local_search>#; \
        s#<maxevaluation>[^<]*</maxevaluation>#<maxevaluation> 60000 </maxevaluation>#; \
        s#<maxtime>[^<]*</maxtime>#<maxtime> 600 </maxtime>#; \
        s#<vtr>[^<]*</vtr>#<vtr> -1e10 </vtr>#; \
        s#<iterprint>[^<]*</iterprint>#<iterprint> 1 </iterprint>#; \
        s#<verbose>[^<]*</verbose>#<seed> ${S} </seed><verbose> 1 </verbose>#" \
    inputs/bbob_noiseless_sacess.xml > "$CFG"
grep -q "<typebench> noiselessBBOB </typebench>" "$CFG" || { echo "typebench not single-function"; exit 2; }
grep -q "<id> ${F} </id>" "$CFG" || { echo "id not set"; exit 2; }
grep -q "<seed> ${S} </seed>" "$CFG" || { echo "seed not inserted"; exit 2; }
grep -q "<solver> cmaes </solver>" "$CFG" || { echo "solver not set"; exit 2; }
grep -q "<maxevaluation> 60000 </maxevaluation>" "$CFG" || { echo "budget not set"; exit 2; }

export HPCOPT_CMAES_SIGMA=$R
export LS_AUDIT=$OUT/ls
export HPCOPT_BOUNDCHK=1
rm -f "$OUT"/ls.rank*.csv

echo "=== task=$SLURM_ARRAY_TASK_ID f=$F rule=$R seed=$S ==="
echo "binary: $(md5sum "$BIN")"

T0=$(date +%s)
srun "$BIN" "$CFG" "$OUT/run/" > "$OUT/stdout.log" 2> "$OUT/stderr.log"
rc=$?
T1=$(date +%s)

{
    echo "label=$LABEL"
    echo "fid=$F"
    echo "rule=$R"
    echo "seed=$S"
    echo "rc=$rc"
    echo "wall=$((T1 - T0))"
    echo "binary=$(md5sum "$BIN" | cut -d' ' -f1)"
} > "$OUT/status.txt"
cat "$OUT/status.txt"
echo "sigma_rule seen: $(grep -ho 'sigma_rule=[^ ]*' "$OUT/stdout.log" | sort -u | tr '\n' ' ')"
echo "fbest: $(grep -h 'fbest:' "$OUT/stdout.log" | tail -1)"
echo "LS rows: $(cat "$OUT"/ls.rank*.csv 2>/dev/null | grep -cv '^bench,')"
exit $rc
