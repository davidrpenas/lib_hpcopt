#!/bin/bash
# The seeded BBOB inputs of block 1mh (THE BUDGET INSIDE AN ITERATION).
#   make_bound_input.sh METHOD FUNC DIM E SEED NDIVERSE EVALMAX PAIR
# METHOD saCeSS or coshade; FUNC the BBOB function id; DIM the dimension (box
# [-5, 5] in every coordinate); E <maxevaluation>; SEED <seed>; NDIVERSE
# <ndiverse> (a number, or "default"); EVALMAX <evalmax>; PAIR the roulette pair
# (e.g. dhc,nlopt.SBPLX: an empty <solver> and that <local_solvers>), or "-" for
# a fixed <solver> dhc.
# These are the evidence inputs of the overshoot the bound removes
# (the configurations it was first measured on): saCeSS on f4 at seed 102
# with <ndiverse> 100 and dhc <evalmax> 200, COSHADE on f3 at seed 4711 with the
# roulette dhc,nlopt.SBPLX and <evalmax> 10000 -- the same fields, the same
# cooperative block per method (saCeSS: evals_threshold 500, mult_num_sendSol 5,
# minimum_num_sendSol 10; coshade: 200, 10, 20), so the same trajectory. Only
# what the block reads differs from them: <maxtime> 1e12 and <vtr> -1e30 (so
# evaluations are the only stop), <iterprint> 1 (the "Final local refinement
# with" and "Initial Pop" lines), <json_output> 1 (results.json, and the files
# HPCOPT_ANYTIME_ALL writes), <detail_output> 0 and <logfile> 0.
# make_input.sh (the output-equivalence input) is a different input and is left
# as it is.
set -u
if [ $# -ne 8 ]; then
    echo "usage: make_bound_input.sh METHOD FUNC DIM E SEED NDIVERSE EVALMAX PAIR" >&2
    exit 2
fi
M=$1; FN=$2; DIM=$3; E=$4; SEED=$5; ND=$6; EM=$7; PAIR=$8
LB=$(for i in $(seq 1 "$DIM"); do printf -- '-5d0,'; done); LB=${LB%,}
UB=$(for i in $(seq 1 "$DIM"); do printf -- '5d0,'; done); UB=${UB%,}
if [ "$PAIR" = "-" ]; then
    SOLVER="<solver> dhc </solver>"
else
    SOLVER="<solver></solver>
            <local_solvers> $PAIR </local_solvers>"
fi
case "$M" in
    saCeSS) ETH=500; MULT=5;  MINS=10 ;;
    *)      ETH=200; MULT=10; MINS=20 ;;
esac
cat <<EOF
<xml>
    <run>
        <typebench> noiselessBBOB </typebench>
        <id> $FN </id>
        <log_scale> 1 </log_scale>
        <detail_output> 0 </detail_output>
        <hdf5_output> 0 </hdf5_output>
        <json_output> 1 </json_output>
        <logfile> 0 </logfile>
        <verbose> 1 </verbose>
        <seed> $SEED </seed>
        <local_search> 1 </local_search>
        <stopping_criteria>
            <maxevaluation> $E </maxevaluation>
            <maxtime> 1e12 </maxtime>
            <vtr> -1e30 </vtr>
            <n_run> 1 </n_run>
        </stopping_criteria>
    </run>
    <method name="$M">
        <user_options>
            <weight> default </weight>
            <tolc> default </tolc>
            <prob_bound> default </prob_bound>
            <nstuck_solution> default </nstuck_solution>
        </user_options>
        <global_options>
            <dim_ref> default </dim_ref>
            <ndiverse> $ND </ndiverse>
            <combination> default </combination>
            <n_stuck> default </n_stuck>
        </global_options>
        <local_options>
            $SOLVER
            <tol> 2 </tol>
            <evalmax> $EM </evalmax>
            <iterprint> 1 </iterprint>
            <n1> 1 </n1>
            <n2> 10 </n2>
            <balance> 0.25 </balance>
            <bestx> default </bestx>
        </local_options>
    </method>
    <parallelization name="cooperative">
        <reception_threshold> 1 </reception_threshold>
        <evals_threshold> $ETH </evals_threshold>
        <mult_num_sendSol> $MULT </mult_num_sendSol>
        <minimum_num_sendSol> $MINS </minimum_num_sendSol>
        <migration_max_time> 10 </migration_max_time>
    </parallelization>
    <problem>
        <dim> $DIM </dim>
        <ineq> 0 </ineq>
        <neq> 0 </neq>
        <int_var> 0 </int_var>
        <bin_var> 0 </bin_var>
        <lb> $LB </lb>
        <ub> $UB </ub>
    </problem>
</xml>
EOF
