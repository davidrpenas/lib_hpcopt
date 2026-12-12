#!/bin/bash
#SBATCH -J coshade_ev
#SBATCH -p short
#SBATCH -t 00:45:00
#SBATCH -N 2
#SBATCH -n 6
#SBATCH --mem-per-cpu=2G
#SBATCH --array=0-22%6
#SBATCH -o runs/coshade_%A_%a.out
#SBATCH -e runs/coshade_%A_%a.err
#
# Phase-11 queue evidence for COSHADE.
#
#   sbatch from the WORKTREE ROOT, and `mkdir -p runs` first -- the two
#   #SBATCH -o/-e paths above are relative to the submit directory and sbatch
#   refuses the job, silently as far as the caller is concerned, if runs/ is
#   not there.  runs/ is gitignored (/runs/ in .gitignore).
#
#       cd $LUSTRE/lib_hpcopt_p11
#       mkdir -p runs
#       sbatch validation/job_coshade_evidence.sh
#
# 23 array tasks:
#   0      BBOB f15 dim 10, maxtime 60, n_run 6, 3 ranks  (-N 1 -n 3)
#   1      the same input, 6 ranks                        (-N 2 -n 6)
#   2-7    AMIGO B2, coshade, the NEW binary,  6 seeds, maxtime 600, 6 ranks
#   8-13   AMIGO B2, coshade, the OLD binary,  6 seeds, the same seeds
#   14-19  AMIGO B2, saCeSS,  the NEW binary,  6 seeds, the same seeds
#   20-22  VEP P1 (pythonNLP), coshade, the NEW binary, 3 seeds
#
# The three B2 arms share their seeds on purpose: the success criterion
# is "no regression vs the pre-phase-11 coshade", and a paired
# comparison is what validation/collect_coshade_evidence.py runs on them.
#
# THE BINARY IS PINNED, NOT bin/paralleltestbed_CORE.  A run that takes minutes
# on the queue while somebody rebuilds the tree is a run whose binary nobody can
# name afterwards.  Both copies live in bin/, which is gitignored in full
# (bin/.gitignore is `*`), and are made before submitting:
#
#       cp bin/paralleltestbed_CORE bin/CORE_phase11_$(git rev-parse --short HEAD)
#       cp $LUSTRE/lib_hpcopt/bin/CORE_phase1_90994083 bin/
#
# COSHADE_BIN / COSHADE_BIN_OLD override either, which is the way to re-run this
# against a later build without editing the file.
set -u

ROOT=${SLURM_SUBMIT_DIR:-$PWD}
# 4ec47ed is HEAD at the time the copy was made.  The last commit that changed
# anything the Makefile compiles is be31ec4; 9d491b8, 940547b, 8dabcb6 and
# 4ec47ed are documentation, TEST_SUITE.md and CMakeLists.txt, none of which
# reaches this binary.
BIN_NEW=${COSHADE_BIN:-$ROOT/bin/CORE_phase11_4ec47ed}
BIN_OLD=${COSHADE_BIN_OLD:-$ROOT/bin/CORE_phase1_90994083}

TID=${SLURM_ARRAY_TASK_ID:-0}
JID=${SLURM_ARRAY_JOB_ID:-$$}
SEEDS=(20260901 20260902 20260903 20260904 20260905 20260906)

# ---------------------------------------------------------------- case table
NRANK="-N 2 -n 6"
if [ "$TID" -eq 0 ]; then
    CASE=bbob_n3;  KIND=bbob; BIN=$BIN_NEW; NRANK="-N 1 -n 3"
    TMPL=inputs/coshade_bbob_validate.xml
elif [ "$TID" -eq 1 ]; then
    CASE=bbob_n6;  KIND=bbob; BIN=$BIN_NEW
    TMPL=inputs/coshade_bbob_validate.xml
elif [ "$TID" -le 7 ]; then
    SEED=${SEEDS[$((TID - 2))]}
    CASE=b2_coshade_new_s$SEED; KIND=b2; BIN=$BIN_NEW
    TMPL=inputs/AMIGO/TEMPLATE_B2_COSHADE.xml
elif [ "$TID" -le 13 ]; then
    SEED=${SEEDS[$((TID - 8))]}
    CASE=b2_coshade_old_s$SEED; KIND=b2; BIN=$BIN_OLD
    TMPL=inputs/AMIGO/TEMPLATE_B2_COSHADE.xml
elif [ "$TID" -le 19 ]; then
    SEED=${SEEDS[$((TID - 14))]}
    CASE=b2_sacess_s$SEED; KIND=b2; BIN=$BIN_NEW
    TMPL=inputs/AMIGO/TEMPLATE_B2_SACESS.xml
else
    SEED=${SEEDS[$((TID - 20))]}
    CASE=vep_p1_s$SEED; KIND=vep; BIN=$BIN_NEW
    TMPL=inputs/Python_P1.xml
fi

OUT=$ROOT/runs/coshade_$JID/$CASE
mkdir -p "$OUT"
echo "case=$CASE kind=$KIND ranks='$NRANK' template=$TMPL"
echo "binary=$BIN"
[ -x "$BIN" ] || { echo "FATAL: $BIN is not there; pin it before submitting"; exit 2; }
[ -f "$ROOT/$TMPL" ] || { echo "FATAL: $ROOT/$TMPL is not there"; exit 2; }

# ------------------------------------------------- environment (job_phase1_gate.sh)
export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
cd "$ROOT" && source env_vars_export.sh
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH

# ------------------------------------------------------------- derived input
# Every case is derived by sed into its own run directory and never edited in
# place: inputs/ is tracked, and a campaign that rewrites a shipped input is a
# campaign whose inputs nobody can read back afterwards.
CFG=$OUT/input.xml
case $KIND in
bbob)
    # The shipped input is evaluation-bounded (maxtime at the 1e12 sentinel)
    # and n_run 1.  Both are replaced: the evidence wants a wall-clock bound
    # the two rank counts share and six solves to distribute over.
    sed -e "s#<maxtime>[^<]*</maxtime>#<maxtime> 60 </maxtime>#" \
        -e "s#<n_run>[^<]*</n_run>#<n_run> 6 </n_run>#" \
        "$TMPL" > "$CFG"
    grep -q "<maxtime> 60 </maxtime>" "$CFG" || { echo "FATAL: maxtime not replaced"; exit 2; }
    grep -q "<n_run> 6 </n_run>"      "$CFG" || { echo "FATAL: n_run not replaced"; exit 2; }
    ;;
b2)
    # <seed> and <hdf5_output> are absent from the AMIGO templates: the seed
    # is what makes the arms paired, and the collector reads results.h5.
    sed -e "s#<maxtime>[^<]*</maxtime>#<maxtime> 600 </maxtime>#" \
        -e "s#<verbose>#<seed> $SEED </seed>\n        <hdf5_output> 1 </hdf5_output>\n        <verbose>#" \
        "$TMPL" > "$CFG"
    grep -q "<seed> $SEED </seed>" "$CFG" || { echo "FATAL: seed not inserted"; exit 2; }
    grep -q "<hdf5_output> 1 </hdf5_output>" "$CFG" || { echo "FATAL: hdf5_output not inserted"; exit 2; }
    ;;
vep)
    # Python_P1.xml ships as saCeSS with <solver> dhc </solver>.  The method is
    # switched the way job_phase1_gate.sh switches it, and the solver is blanked
    # so that COSHADE runs the regime the other two families run -- a non-empty
    # <solver> means a fixed solver on every worker and no roulette.
    sed -e "s#<method name=\"[^\"]*\">#<method name=\"coshade\">#" \
        -e "s#<solver>[^<]*</solver>#<solver></solver>#" \
        -e "s#<maxtime>[^<]*</maxtime>#<maxtime> 600 </maxtime>#" \
        -e "s#<verbose>#<seed> $SEED </seed>\n        <hdf5_output> 1 </hdf5_output>\n        <verbose>#" \
        "$TMPL" > "$CFG"
    grep -q "<method name=\"coshade\">" "$CFG" || { echo "FATAL: method not switched"; exit 2; }
    grep -q "<seed> $SEED </seed>" "$CFG" || { echo "FATAL: seed not inserted"; exit 2; }
    ;;
esac

# ----------------------------------------------------------------- MPI probe
# validation/mpi_request_probe.c counts the MPI requests still outstanding at
# MPI_Finalize and prints one MPI-PROBE line per rank.  Built into the case
# directory rather than into validation/: array tasks start together and two of
# them writing one .so is a truncated .so.  LD_PRELOAD has to travel through
# --export or srun drops it, which is the recipe job_phase1_gate.sh uses.
PROBE=$OUT/mpi_request_probe.so
if ! mpicc -shared -fPIC -o "$PROBE" validation/mpi_request_probe.c 2> "$OUT/probe_build.log"; then
    echo "WARNING: the MPI probe did not build; running without it"
    cat "$OUT/probe_build.log"
    PROBE=""
fi

# --------------------------------------------------------------------- run
srun $NRANK hostname | sort | uniq -c
if [ -n "$PROBE" ]; then
    srun $NRANK --export=ALL,LD_PRELOAD=$PROBE "$BIN" "$CFG" "$OUT/run/" > "$OUT/stdout.log" 2> "$OUT/stderr.log"
else
    srun $NRANK "$BIN" "$CFG" "$OUT/run/" > "$OUT/stdout.log" 2> "$OUT/stderr.log"
fi
rc=$?

# ------------------------------------------------------------------ evidence
# Printed into runs/coshade_%A_%a.out so that the array log alone says whether
# the run is usable, without opening the run directory.
echo "rc=$rc"
echo "results.h5 count: $(find "$OUT/run" -name results.h5 2>/dev/null | wc -l)"
echo "MPI errors: $(grep -c 'MPI_ERR' "$OUT/stderr.log")"
echo "probe lines: $(grep -c 'MPI-PROBE rank' "$OUT/stderr.log")"
grep 'MPI-PROBE rank' "$OUT/stderr.log"
echo "COSHADE adapt decisions: $(grep -c 'COSHADE adapt:' "$OUT/stdout.log")"
echo "Reception lines:"
grep '] Reception:' "$OUT/stdout.log"
grep -h 'COSHADE master: received=' "$OUT/stdout.log"
echo "TOTAL EVALUATIONS per solve (first 5, min, mean):"
grep -h -oE "TOTAL EVALUATIONS *: *[0-9]+" "$OUT"/run/p*/run*/logfile_id0 2>/dev/null \
    | grep -oE "[0-9]+$" \
    | awk 'NR<=5{print} {s+=$1; n++; if(min==""||$1<min)min=$1} END{if(n)print "min="min" mean="s/n" n="n}'
exit $rc
