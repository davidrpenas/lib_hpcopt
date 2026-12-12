#!/bin/bash
#SBATCH -J p2smoke
#SBATCH -p short
#SBATCH -t 00:15:00
#SBATCH -N 1
#SBATCH -n 3
#SBATCH --mem-per-cpu=2G
#SBATCH --array=0-15%2
#SBATCH -o slurm_%A_%a.out
#SBATCH -e slurm_%A_%a.err
#
# Phase-2 smoke of the local solvers (task 2.8).
#
# Same shape as the round-1 smoke of the local solvers: one solver per array
# task, VEP P1, saCeSS on 3 processes, 600 s of maxtime, LS_AUDIT on so that
# every entry to and exit from the local search is recorded. What it answers is
# the same question as round 1 -- does the solver get dispatched, does it run,
# does it improve the point it was given -- but now on the phase-2 binary, so
# the improvement fractions can be diffed against the round-1 reference.
#
# Round-1 reference (job 9260368, and 9260550 after the BOBYQA fix), VEP P1:
#   misqp 30/100%  SBPLX 31/100%  BOBYQA 37/100%  PRAXIS 31/100%
#   LBFGS 14/100%  VAR1 10/100%   cmaes 27/0% (pre-fix) -> 19% after
#   dhc 100%  dn2gb ~93%  dn2fb ~88%  fides ~42%
#   (fidesc and fidesc.gn, added 2026-12-05, have no round-1 reference)
#
# THREE THINGS ARE DELIBERATELY DIFFERENT FROM ROUND 1:
#
# 1. misqp is NOT in the VEP list. misqp is a MINLP solver; smoking it on a
#    continuous 85-dimensional problem measures nothing about the solver and
#    everything about how it degrades. It gets its own two tasks on
#    inputs/TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml (int_var + inequalities),
#    at <evalmax> 100 and <evalmax> 1000, to measure how many evaluations each
#    local search really spends against its own cap. That number is the input
#    to task 2.9 (an nl2sol-style floor for misqp).
#
# 2. <iterprint> is forced to 1. It is print-only -- localsolver.f90 gates only
#    printlsinitlog/printlsendlog on it -- and printlsendlog is the only place
#    that records the evaluations spent by ONE local search. Without it there is
#    no per-search evaluation count to report.
#
# 3. One control task: the round-6 continuous constraints template with dhc,
#    run to check that the reported point is still feasible (worst constraint
#    violation <= 1e-5). It is a regression control, not a measurement.
#
# Submit from the repo root:  sbatch validation/job_phase2_smoke.sh
set -u

ROOT=$LUSTRE/lib_hpcopt
# The default binary predates fidesc: tasks 11-12 (fidesc, fidesc.gn) need
# P2_BIN pointing at a pinned copy built from feat/fidesc-local-solver or later.
BIN=${P2_BIN:-$ROOT/bin/CORE_phase2_fd2332fc}
BASE=$LUSTRE/lib_hpcopt_runs/2026-09-12/p2smoke

# The label is the directory name and the collector's key. The thirteen first
# are also the literal <solver> string; the last three are not.
LABEL=(dhc nl2sol.dn2fb nl2sol.dn2gb nlopt.SBPLX nlopt.BOBYQA nlopt.PRAXIS \
       nlopt.LBFGS nlopt.VAR1 cmaes fides fides.gn fidesc fidesc.gn \
       misqp_e100 misqp_e1000 ctrl_constraints_dhc)
S=${LABEL[$SLURM_ARRAY_TASK_ID]}

OUT=$BASE/$S
rm -rf "$OUT"; mkdir -p "$OUT"

export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
cd "$ROOT" && source env_vars_export.sh
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH

CFG=$OUT/input.xml
case "$S" in
    misqp_e100|misqp_e1000)
        EV=${S#misqp_e}
        # The MINLP template already asks for misqp; the substitution is kept
        # anyway so the config is self-describing and a template edit cannot
        # silently change which solver was measured.
        # <vtr> is relaxed on purpose: the template stops at the declared
        # optimum -40.9575, which a dim-4 MINLP reaches in seconds, and a run
        # that ends after two local searches gives no distribution of
        # per-search evaluation counts. This task measures spend, not quality.
        sed -E "s#<solver>[^<]*</solver>#<solver> misqp </solver>#; \
                s#<local_search>[^<]*</local_search>#<local_search> 1 </local_search>#; \
                s#<maxtime>[^<]*</maxtime>#<maxtime> 120 </maxtime>#; \
                s#<vtr>[^<]*</vtr>#<vtr> -1e10 </vtr>#; \
                s#<evalmax>[^<]*</evalmax>#<evalmax> ${EV} </evalmax>#; \
                s#<iterprint>[^<]*</iterprint>#<iterprint> 1 </iterprint>#; \
                s#<verbose>[^<]*</verbose>#<seed> 12345 </seed><verbose> 1 </verbose>#" \
            inputs/TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml > "$CFG"
        ;;
    ctrl_constraints_dhc)
        # Round-6 control: the shipped continuous constrained example, its own
        # solver (dhc), its own maxtime. Only iterprint and the seed change, so
        # the feasibility verdict is comparable with round 6.
        sed -E "s#<solver>[^<]*</solver>#<solver> dhc </solver>#; \
                s#<iterprint>[^<]*</iterprint>#<iterprint> 1 </iterprint>#; \
                s#<verbose>[^<]*</verbose>#<seed> 12345 </seed><verbose> 1 </verbose>#" \
            inputs/TEMPLATE_CONSTRAINTS_EXAMPLE.xml > "$CFG"
        ;;
    *)
        sed -E "s#<solver>[^<]*</solver>#<solver> ${S} </solver>#; \
                s#<local_search>[^<]*</local_search>#<local_search> 1 </local_search>#; \
                s#<maxtime>[^<]*</maxtime>#<maxtime> 600 </maxtime>#; \
                s#<iterprint>[^<]*</iterprint>#<iterprint> 1 </iterprint>#; \
                s#<verbose>[^<]*</verbose>#<seed> 12345 </seed><verbose> 1 </verbose>#" \
            inputs/Python_P1.xml > "$CFG"
        ;;
esac
grep -q "<seed>" "$CFG" || { echo "seed not inserted"; exit 2; }
grep -q "<iterprint> 1 </iterprint>" "$CFG" || { echo "iterprint not forced"; exit 2; }

export OPENBLAS_NUM_THREADS=1
export LS_AUDIT=$OUT/ls
export HPCOPT_BOUNDCHK=1
rm -f "$OUT"/ls.rank*.csv
mkdir -p "$OUT/run"

echo "=== task=$SLURM_ARRAY_TASK_ID label=$S ==="
echo "binary: $(md5sum "$BIN")"
grep -E "<solver>|<maxtime>|<evalmax>|<vtr>|<seed>" "$CFG"
srun hostname | sort | uniq -c

T0=$(date +%s)
srun "$BIN" "$CFG" "$OUT/run/" > "$OUT/stdout.log" 2> "$OUT/stderr.log"
rc=$?
T1=$(date +%s)

{
    echo "label=$S"
    echo "rc=$rc"
    echo "wall=$((T1 - T0))"
    echo "binary=$(md5sum "$BIN" | cut -d' ' -f1)"
} > "$OUT/status.txt"
cat "$OUT/status.txt"

# A first look while the job is still in the log; the real table comes from
# validation/collect_phase2_smoke.py over $BASE.
echo "LS rows: $(cat "$OUT"/ls.rank*.csv 2>/dev/null | grep -cv '^bench,')"
echo "improved: $(cat "$OUT"/ls.rank*.csv 2>/dev/null | awk -F, '$6==1' | wc -l)"
exit $rc
