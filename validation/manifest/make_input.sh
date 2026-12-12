#!/bin/bash
# The short seeded BBOB input every run of the output-equivalence work uses.
#   make_input.sh METHOD MAXTIME MAXEVAL VTR VERBOSE DETAIL HDF5 JSON LOGFILE DIM [FUNC] [PAIR]
# Same method block for all nine methods (it ran all nine on 2026-10-17); the
# seed fixes the trajectory of a single process, <migration_max_time> 1 keeps
# CeSS from overshooting a short <maxtime> by its 10-second migration period.
# PAIR (shade, coshade): the roulette pair, e.g. dhc,nlopt.SBPLX -- the input
# then has an empty <solver> and that <local_solvers>, as the shipped
# inputs/coshade_bbob_validate.xml does; absent or "-": a fixed <solver> dhc.
set -u
M=$1; T=$2; E=$3; V=$4; VB=$5; DT=$6; H5=$7; JS=$8; LG=$9; DIM=${10}; FN=${11:-1}; PAIR=${12:--}
LB=$(for i in $(seq 1 "$DIM"); do printf -- '-5d0,'; done); LB=${LB%,}
UB=$(for i in $(seq 1 "$DIM"); do printf -- '5d0,'; done); UB=${UB%,}
if [ "$PAIR" = "-" ]; then
    SOLVER="<solver> dhc </solver>"
else
    SOLVER="<solver></solver>
            <local_solvers> $PAIR </local_solvers>"
fi
cat <<EOF
<xml>
    <run>
        <typebench> noiselessBBOB </typebench>
        <id> $FN </id>
        <log_scale> 1 </log_scale>
        <detail_output> $DT </detail_output>
        <hdf5_output> $H5 </hdf5_output>
        <json_output> $JS </json_output>
        <logfile> $LG </logfile>
        <verbose> $VB </verbose>
        <seed> 12345 </seed>
        <local_search> 1 </local_search>
        <stopping_criteria>
            <maxevaluation> $E </maxevaluation>
            <maxtime> $T </maxtime>
            <vtr> $V </vtr>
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
            <ndiverse> default </ndiverse>
            <combination> default </combination>
            <n_stuck> default </n_stuck>
        </global_options>
        <local_options>
            $SOLVER
            <tol> 2 </tol>
            <evalmax> 10000 </evalmax>
            <iterprint> 0 </iterprint>
            <n1> 1 </n1>
            <n2> 10 </n2>
            <balance> 0.25 </balance>
            <bestx> default </bestx>
        </local_options>
    </method>
    <parallelization name="cooperative">
        <reception_threshold> 1 </reception_threshold>
        <evals_threshold> 1000 </evals_threshold>
        <mult_num_sendSol> 10 </mult_num_sendSol>
        <minimum_num_sendSol> 20 </minimum_num_sendSol>
        <migration_max_time> 1 </migration_max_time>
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
