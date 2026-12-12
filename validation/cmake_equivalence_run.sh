#!/bin/bash
# Task 8.5 -- the task-8.3 equivalence, reduced to one seeded run and driven by
# ctest as the `cmake_h5_compare` case.
#
#     validation/cmake_equivalence_run.sh <binary A> <binary B> [workdir]
#
# Both binaries are run on the SAME seeded single-function input, at the same
# rank count, and every file the run writes is compared: the convergence CSV
# with its clock column removed, the gantt/percentage tables the same way, the
# two verbose logfiles with their timestamps stripped, and results.h5 through
# validation/cmake_h5_compare.py (numpy array_equal, no tolerance).  Anything
# that differs anywhere but in a clock, or in the timing of the worker's
# exchange with the master (see below), is a difference between the two builds.
#
# WHY THE INPUT IS WRITTEN HERE AND NOT TAKEN FROM inputs/.  The comparison is
# only worth making if the trajectory is a function of the seed alone, and that
# needs a fixture nobody else can move: a fixed <seed>, an EVALUATION budget
# rather than a time budget (a time-bounded run is not reproducible), a <vtr>
# that cannot be reached so that the budget is what ends the run, and
# <verbose> 0 -- at <verbose> 1 this configuration writes a 287 MB logfile.
# inputs/TEMPLATE_BBOB.xml has none of those: it is dim 100, verbose 1, no
# seed, no n_run, a reachable vtr, and no <detail_output>/<hdf5_output>, so
# rewriting it here would be a longer and more fragile thing than writing the
# eleven lines that matter.  This is the t83_f1.xml of task 8.3 plus one line,
# <finish> (WHY THE FINAL REFINEMENT IS NLOPT, below).
#
# WHY TWO RANKS.  Not a choice: src/method_module/solversinterface.c:77-163
# refuses every cooperative method below two ranks (exit 39/40), and
# src/input_module/input_module.c:1475-1550 refuses the two sequential methods
# in an MPI build (ERROR[31]).  No (binary, input) pair in this tree optimises
# anything at one rank in an MPI build.  Two ranks is also the largest rank
# count that is line-comparable at all: rank 0 is the master and rank 1 the only
# slave, so there is no migration to race and the trajectory stays a function of
# the seed.  Task 8.3 measured that (two runs of ONE binary agree clocklessly)
# before comparing two binaries with it; the record of the exchange with the
# master is not, and the final refinement was not (WHY THE EXCHANGE ... and
# WHY THE FINAL REFINEMENT ..., below).
#
# WHY THE BUDGET GUARD IS LEFT ARMED.  Task 8.3 had to run this with
# LSBUDGET_GLOBAL=0: with the guard armed an evaluation-bounded saCeSS run did
# not terminate, because the latch in src/method_module/ls_budget.c ended the
# evaluations without ending the solve.  Commit b1f755f fixed that, so the
# default is now what is measured -- the script UNSETS the variable rather than
# trusting the caller's environment, so an inherited LSBUDGET_GLOBAL=0 cannot
# quietly turn this back into the 8.3 run.
#
# WHY THE EXCHANGE WITH THE MASTER IS NOT DIFFED LINE BY LINE.  At two ranks
# the computation is a function of the seed, but the worker's conversation with
# the master is not: every message is answered whenever the other side next
# tests for it, never waited for, so how many times a message is repeated before
# its answer arrives, and at which iteration the answer is read, is set by the
# scheduler.  Two byte-identical binaries showed it in two ways inside the run
# (and once more after it: WHY THE FINAL REFINEMENT IS NLOPT):
#
#   - ADAPTATION REQUESTS.  The worker asks the master for a new configuration
#     ("SEND ADAPTING SIGNAL TO MASTER") once it has made more than
#     nvar * <evals_threshold> = 10 000 evaluations since `last_evals`, and asks
#     again only after the answer has reached it: pending_adaptation is set
#     where the request is sent
#     (src/method_module_fortran/eSS/parallelscattersearchfunctions.f90:323-339)
#     and cleared where an answer is read (:344-429), an MPI_Irecv that is
#     tested (src/method_module/eSS/parallel_functions_cooperative_eSS.c:677).
#     When the answer to iteration k's request is late, iteration k+1 sends
#     nothing.  99 against 98 request lines in 6 of 7 runs on 2026-11-25, the
#     missing one anywhere from diff-evals 22981 to 55469.
#   - SOLUTIONS.  The worker sends its best whenever it beats the best it last
#     heard from the master by the threshold (:563-591, "CHECK TO SEND",
#     "ASYNCH SEND"), and hears only when the master's echo is read.  A late
#     echo means the same 79.48 sent three more times, three more "New solution
#     received" lines on the master, the echo's "RECEPTION" lines three
#     iterations later, a larger `send sol` counter, a later `last_evals`
#     (:576, so the adaptation requests move too) and six more Gantt rows (2 of
#     30 pairs on 2026-11-26; in one of them 8 sends against 1).
#
# Inside the run none of it reaches the computation, and at two ranks that is
# provable rather than observed.  Every adaptation answer is a refusal: the master zeroes the
# requesting worker's score before ranking the workers (:2201), with one worker
# that is also the best score, so `slaveScore(bestid) .NE. 0` (:2223) is false
# -- MAX_ADAPT = floor((NPROC-1)/2) = 0 (:82) says the same -- and a refusal
# changes nothing but pending_adaptation (accept=0 skips :346-427).  Every
# solution the master sends back is the worker's own, which its reference set
# already holds ("RECEPTION NOT ACCEPTED ... there is a better solution in
# REFSET").  And a send changes the worker's counters and `last_evals`, which
# only the adaptation request reads.  So the exchange is treated like a clock:
#
#   - its lines are removed from both logfiles before the diff: on the worker
#     the requests, CHECK TO SEND, ASYNCH SEND, the echo's RECEPTION and every
#     RECEPTION NOT ACCEPTED; on the master the "New solution received" and
#     ACCEPT CANDIDATE lines and the count of submitted solutions; and blank
#     lines, which the exchange writes and nothing else needs;
#   - the Gantt tables (gantt_id*.csv and their copies in results.h5) are a
#     timeline of those events: state 3 is written after an exchange (:590
#     after a worker's send, :237 in the master's loop) and a 1 before it
#     (:576, :192). They are compared with the 3s removed and repeated states
#     merged, which leaves the worker's local searches (each one a 1 then a
#     2) -- the same rule in validation/cmake_h5_compare.py;
#   - what still binds it: both runs must have exchanged (a request, a send
#     and an accepted candidate in each, or in neither), and the master's final
#     SOLUTION/XSOLUTION, the configuration it holds, percentage_id0.csv and
#     everything the worker computed stay diffed exactly;
#   - what would mean the claim is wrong is NOT removed and still fails: a
#     reception the worker accepts ("RECEPTION - ACCEPTED"), an accepted
#     adaptation ("ADAPTING THREAD", "SEND ADAPTING THREAD"), any change in
#     the iterations, the reference set, the local searches or the counts.
#     At HPCOPT_EQ_NP > 2 those do become timing-dependent and this script
#     claims nothing.
#
# WHY THE FINAL REFINEMENT IS NLOPT.  The one place where the exchange DID
# reach the computation was the final refinement, after the worker has tripped
# the stop and sent it: dhc polls for a stop message at every step of its inner
# loop (src/method_module_fortran/eSS/localsolvers/dhc/dhc.f90:217-224, under
# getdistcriteria, which saCeSS sets to 1) and returns as soon as one has
# arrived (MPI_Test on the stop receive, cooperativempitestess_ in
# parallel_functions_cooperative_eSS.c).  With the stop there in time the
# refinement made one evaluation, late two: TOTAL EVALUATIONS and
# /global/n_eval 60002 against 60003, in 2 of 24 pairs and 1 of 60 lone runs, the
# evaluation bound's own counters identical in all of them (close at 60001,
# HPCOPT_BUDGET_DEBUG=1).  NLopt bounds itself with its own clock against
# <maxtime>, here 1e10, and polls no message (callnlopt_ in
# src/method_module/localsolvers.c), so <finish> names nlopt.SBPLX: the local
# searches inside the run are still dhc, the refinement is deterministic (60398
# evaluations, 60 of 60 runs), and the C NLopt wrapper is compared as well.
set -u

usage() {
    echo "usage: $0 <binary A> <binary B> [workdir]" >&2
    echo "       both paths are used as given; relative ones resolve against" >&2
    echo "       the repository root, which is where this script cds." >&2
}

[ $# -ge 2 ] || { usage; exit 2; }

BIN_A=$1
BIN_B=$2
KEEP=${HPCOPT_KEEP:-0}
NP=${HPCOPT_EQ_NP:-2}

cd "$(dirname "$0")/.." || exit 2
ROOT=$PWD
# Open MPI's session directory on node-local disk, not under a TMPDIR on Lustre:
# the same default as validation/run_all_tests.sh (see the helper's header).
# shellcheck disable=SC1091
. "$ROOT/validation/ompi_session_dir.sh"
echo "Open MPI session directory base: ${OMPI_MCA_orte_tmpdir_base:-<unset>} ($OMPI_TMPDIR_ORIGIN)"

# `module` is an exported shell function here (Lmod) and a plain `bash` -- or
# ctest -- inherits it.  A shell that did not get it has to source Lmod's
# initialisation first; if that is impossible, say so once instead of letting
# two runs fail on a missing mpirun.  Same guard, same reason, as the head of
# validation/run_all_tests.sh.
if ! type module >/dev/null 2>&1; then
    for _init in /usr/share/lmod/lmod/init/bash /etc/profile.d/modules.sh; do
        # shellcheck disable=SC1090
        [ -r "$_init" ] && . "$_init" && break
    done
fi
if ! type module >/dev/null 2>&1; then
    echo "FATAL: 'module' is not available in this shell and neither"
    echo "       /usr/share/lmod/lmod/init/bash nor /etc/profile.d/modules.sh"
    echo "       could be sourced. Both halves of this script load their own"
    echo "       modules, so there is nothing it can do without it."
    exit 2
fi

for B in "$BIN_A" "$BIN_B"; do
    if [ ! -x "$B" ]; then
        echo "FAIL: $B is not an executable file."
        echo "      Build both before running this: \`make BENCH=CORE\` for the"
        echo "      Makefile side and \`cmake --build <dir>\` for the CMake side."
        exit 1
    fi
done

if [ $# -ge 3 ]; then
    WORK=$3
    mkdir -p "$WORK" || exit 2
else
    WORK=$(mktemp -d) || exit 2
fi
cleanup() { [ "$KEEP" = "1" ] || rm -rf "$WORK"; }
trap cleanup EXIT

echo "A   = $BIN_A  md5=$(md5sum "$BIN_A" | cut -d' ' -f1)"
echo "B   = $BIN_B  md5=$(md5sum "$BIN_B" | cut -d' ' -f1)"
echo "np  = $NP   work=$WORK   keep=$KEEP"

CFG=$WORK/eq_f1.xml
cat > "$CFG" <<'EOF'
<xml>
    <run>
        <typebench> noiselessBBOB </typebench>
        <id> 1 </id>
        <log_scale> 1 </log_scale>
        <detail_output> 1 </detail_output>
        <hdf5_output> 1 </hdf5_output>
        <verbose> 0 </verbose>
        <seed> 12345 </seed>
        <local_search> 1 </local_search>
        <stopping_criteria>
            <maxevaluation> 60000 </maxevaluation>
            <maxtime> 1e10 </maxtime>
            <vtr> -1e30 </vtr>
            <n_run> 1 </n_run>
        </stopping_criteria>
    </run>
    <method name="saCeSS">
        <user_options>
            <weight> default </weight>
            <tolc> default </tolc>
            <prob_bound> default </prob_bound>
            <nstuck_solution> default </nstuck_solution>
        </user_options>
        <global_options>
            <dim_ref> default </dim_ref>
            <ndiverse> default </ndiverse>
            <combination> default </combination>
            <n_stuck> default </n_stuck>
        </global_options>
        <local_options>
            <solver> dhc </solver>
            <tol> 2 </tol>
            <evalmax> 10000 </evalmax>
            <iterprint> 0 </iterprint>
            <n1> 1 </n1>
            <n2> 10 </n2>
            <balance> 0.25 </balance>
            <bestx> default </bestx>
            <finish> nlopt.SBPLX </finish>
        </local_options>
    </method>
    <parallelization name="cooperative">
        <reception_threshold> 1 </reception_threshold>
        <evals_threshold> 1000 </evals_threshold>
        <mult_num_sendSol> 10 </mult_num_sendSol>
        <minimum_num_sendSol> 20 </minimum_num_sendSol>
        <migration_max_time> 10 </migration_max_time>
    </parallelization>
    <problem>
        <dim> 10 </dim>
        <ineq> 0 </ineq>
        <neq> 0 </neq>
        <int_var> 0 </int_var>
        <bin_var> 0 </bin_var>
        <lb> -5d0,-5d0,-5d0,-5d0,-5d0,-5d0,-5d0,-5d0,-5d0,-5d0 </lb>
        <ub> 5d0,5d0,5d0,5d0,5d0,5d0,5d0,5d0,5d0,5d0 </ub>
    </problem>
</xml>
EOF

# ---------------------------------------------------------------------------
# The two runs, in a subshell so that the binary's environment (openmpi,
# hdf5/1.12.1, env_vars_export.sh, python/3.9.9 on LD_LIBRARY_PATH) never
# reaches the h5py step below, which needs python/3.10.8 instead.  This is the
# same split, and the same recipe, as load_binary_env in
# validation/run_all_tests.sh (its lines 58-60 and 90-104).
# ---------------------------------------------------------------------------
(
    module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl >/dev/null 2>&1
    export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
    set +u
    . "$ROOT/env_vars_export.sh" >/dev/null 2>&1
    set -u
    export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:${LD_LIBRARY_PATH:-}
    case "$(python3 -V 2>&1)" in
        *" 3.9"*) ;;
        *)  echo "FAIL: the binary environment did not give python 3.9 (got"
            echo "      $(python3 -V 2>&1)). The CORE binary is linked against"
            echo "      libpython3.9; neither run below would start."
            exit 1 ;;
    esac
    command -v mpirun >/dev/null 2>&1 || { echo "FAIL: no mpirun on PATH"; exit 1; }
    # The point of this task: the guard is left at its default.  Unset and not
    # `export LSBUDGET_GLOBAL=1`, because 1 is not what the source reads as the
    # default -- absent is (src/method_module/ls_budget.c:554).
    unset LSBUDGET_GLOBAL
    RC=0
    for pair in "a:$BIN_A" "b:$BIN_B"; do
        tag=${pair%%:*}; bin=${pair#*:}
        out=$WORK/run_$tag
        rm -rf "$out"
        T0=$(date +%s)
        timeout 900 mpirun --oversubscribe -np "$NP" "$bin" "$CFG" "$out" \
            > "$WORK/run_$tag.stdout" 2>&1
        rc=$?
        echo "run $tag: rc=$rc  wall=$(( $(date +%s) - T0 ))s  out=$out"
        if [ "$rc" -ne 0 ]; then
            echo "FAIL: $bin exited $rc. Last lines:"
            tail -15 "$WORK/run_$tag.stdout" | sed 's/^/      /'
            RC=1
        fi
    done
    exit $RC
) || exit 1

FAIL=0
A=$WORK/run_a
B=$WORK/run_b

# The banner lines: totals and the final fx to the last digit printed.
if diff <(grep -E "TOTAL EVALUATIONS|AVERAGE ITERATIONS|EVALUATION FAILED|REFUSED BY THE BUDGET GUARD|SKIPPED BY THE TIME GUARD|fbest" "$WORK/run_a.stdout") \
        <(grep -E "TOTAL EVALUATIONS|AVERAGE ITERATIONS|EVALUATION FAILED|REFUSED BY THE BUDGET GUARD|SKIPPED BY THE TIME GUARD|fbest" "$WORK/run_b.stdout") > "$WORK/stdout.diff"; then
    echo "ok  : the run banners agree (evaluations, iterations, failed, skipped, fbest)"
    grep -E "TOTAL EVALUATIONS|REFUSED BY THE BUDGET GUARD|SKIPPED BY THE TIME GUARD" "$WORK/run_a.stdout" | sed 's/^/      /'
else
    echo "FAIL: the run banners differ:"
    sed 's/^/      /' "$WORK/stdout.diff"
    FAIL=1
fi

# Column 1 of every CSV this run writes is the wall clock.  Two runs of ONE
# binary differ there and nowhere else (task 8.3, section 5), so it is cut on
# both sides; everything after it is the computation.
csvs=0
for f in "$A"/*.csv; do
    [ -e "$f" ] || continue
    n=$(basename "$f")
    csvs=$((csvs+1))
    if [ ! -e "$B/$n" ]; then
        echo "FAIL: $n was written by A and not by B"
        FAIL=1
        continue
    fi
    # A Gantt table is a timeline of the exchange: 3s out, repeats merged
    # (WHY THE EXCHANGE ..., header).
    case $n in
        gantt_id*) view() { cut -d, -f2- "$1" | grep -vx 3 | uniq; } ;;
        *)         view() { cut -d, -f2- "$1"; } ;;
    esac
    if ! diff <(view "$f") <(view "$B/$n") > "$WORK/$n.diff"; then
        echo "FAIL: $n differs outside its clock column:"
        head -10 "$WORK/$n.diff" | sed 's/^/      /'
        FAIL=1
    fi
done
[ "$csvs" -gt 0 ] || { echo "FAIL: run A wrote no CSV at all"; FAIL=1; }
[ "$FAIL" -eq 1 ] || echo "ok  : $csvs CSV files identical with the clock column removed (Gantt: 3s out, repeats merged)"

# The verbose logfiles, with the three timestamp shapes stripped and the
# exchange with the master set aside (WHY THE EXCHANGE ..., header).
strip='s/CURRENT TIME:\? *[0-9.]\+//; s/TIME\[[0-9.]\+\]//; s/- [0-9.]\+ seconds spent/- SEC spent/'
exchange='SEND ADAPTING SIGNAL TO MASTER|CHECK TO SEND|ASYNCH SEND|RECEPTION -   Candidate_from_Master|RECEPTION NOT ACCEPTED|MASTER - New solution received|MASTER ACCEPT CANDIDATE'
view_log() {
    sed "$strip; s/---> [0-9]\+ submitted solutions/---> N submitted solutions/" "$1" |
        grep -Ev "$exchange" | grep -v '^[[:space:]]*$'
}
logs=0
logfail=0
for f in "$A"/logfile_*; do
    [ -e "$f" ] || continue
    n=$(basename "$f")
    logs=$((logs+1))
    if ! diff <(view_log "$f") <(view_log "$B/$n") > "$WORK/$n.diff"; then
        echo "FAIL: $n differs outside its timestamps and the exchange with the master:"
        head -10 "$WORK/$n.diff" | sed 's/^/      /'
        logfail=1
    fi
done
# Both runs exchanged, or neither did: a request and a send on the worker, an
# accepted candidate on the master.
xa=""; xb=""
for k in "SEND ADAPTING SIGNAL TO MASTER" "ASYNCH SEND" "MASTER ACCEPT CANDIDATE"; do
    ca=$(cat "$A"/logfile_* 2>/dev/null | grep -c -- "$k")
    cb=$(cat "$B"/logfile_* 2>/dev/null | grep -c -- "$k")
    xa="$xa $ca"; xb="$xb $cb"
    if [ "$(( ca > 0 ))" -ne "$(( cb > 0 ))" ]; then
        echo "FAIL: only one run wrote \"$k\" (A $ca, B $cb)"
        logfail=1
    fi
done
if [ "$logs" -gt 0 ] && [ "$logfail" -eq 0 ]; then
    echo "ok  : $logs logfiles identical with the timestamps and the exchange stripped"
    echo "      exchange (requests, sends, master accepts): A$xa, B$xb"
fi
[ "$logfail" -eq 0 ] || FAIL=1

# results.h5, in the gate's python rather than the binary's.
if [ ! -f "$A/results.h5" ] || [ ! -f "$B/results.h5" ]; then
    echo "FAIL: one of the two runs wrote no results.h5. <hdf5_output> is 1 in"
    echo "      the input above, so this is a merge failure -- and a full Lustre"
    echo "      quota looks exactly like one (output_hdf5.c:752)."
    FAIL=1
else
    (
        # Purge first: loading cesga/2020 on top of the stack env_vars_export.sh
        # leaves behind re-loads it and unloads its dependents in cascade, and
        # the load never reaches python/3.10.8 (see load_gate_env in
        # run_all_tests.sh). This subshell is the block, so the purge stays here.
        module purge >/dev/null 2>&1
        module load cesga/2020 python/3.10.8 >/dev/null 2>&1
        case "$(python3 -V 2>&1)" in
            *" 3.10"*) ;;
            *)  echo "FAIL: 'module load cesga/2020 python/3.10.8' did not give"
                echo "      python 3.10 (got $(python3 -V 2>&1)); h5py lives in"
                echo "      ~/.local/lib/python3.10/site-packages."
                exit 1 ;;
        esac
        python3 "$ROOT/validation/cmake_h5_compare.py" "$A/results.h5" "$B/results.h5"
    ) || FAIL=1
fi

echo
if [ "$FAIL" -eq 0 ]; then
    echo ">>> CMAKE/MAKEFILE EQUIVALENCE: IDENTICAL (clocks excepted)"
else
    echo ">>> CMAKE/MAKEFILE EQUIVALENCE: DIFFERENCES FOUND"
fi
exit $FAIL
