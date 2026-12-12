#!/bin/bash
#SBATCH -J asanseq
#SBATCH -p short
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem-per-cpu=8G
#SBATCH -t 01:00:00
#SBATCH -o validation/logs/asanseq_%j.out
#SBATCH -e validation/logs/asanseq_%j.err
#
# Task 6.6 -- sequential AddressSanitizer/LeakSanitizer campaign on a compute
# node, over the nine routes of the phase-6 memory checks and the six fidesc
# routes.
#
# WHY A SEPARATE TREE. The shared checkout is built gnu-mpi and may be rebuilt by
# other jobs or users while this one runs; an ASan build needs `make clean` plus its own CFLAGS, so
# it is made in a COPY ($TREE below) and the shared .toolchain stamp is never
# touched. This script therefore never compiles anything: it only runs the
# binary that already sits in $TREE/bin/paralleltestbed_CORE_gnu-seq.
#
# WHY gnu-seq. input_module.c exits with ERROR[32] for every cooperative method
# (saCeSS, CeSS, coshade, saCDE, eSSm, aCeSS_dist, hyper) when MPI2 is not
# defined, and the MPI build exits with ERROR[31] for the two sequential ones.
# So the routes below all rewrite <method name=...> to ScatterSearch or shade,
# which are exactly the two this binary accepts. Running one process also means
# one leak report per route instead of N racing ones.
#
# WHY THE INPUTS ARE COPIES. The shipped templates carry production budgets
# (maxtime up to 10800 s). Each route gets a copy under $EVID/cfg with
# maxtime 60 and vtr -1e10, so that no route stops early on a target value and
# the nine of them still fit in the hour. ASan costs roughly 2x wall time, and
# maxtime is checked against the wall clock, so the budget holds either way.
# EXCEPT THE AMIGO fides-family routes (SEARCH_BUDGET_ROUTES below): under ASan
# a B2/B4 ScatterSearch can spend its whole 60 s before its first local search,
# so the time guard refused the searches (job 12444252: niter=0, local_evals=0
# on b2_fides, b2_fidesc_gn and b4_fidesc_gn) and the route measured nothing
# about the solver. Those routes get maxtime SEARCH_MAXTIME, <n1> 1 </n1>
# <n2> 1 </n2> and a matching timeout, and every fides-family route must show
# at least one search that evaluated (NO_SEARCH below).
#
# Usage:  sbatch validation/job_asan_seq.sh b2_fidesc_gn b4_fidesc_gn b2_fides
# NAME THE ROUTES. A bare call runs all fifteen, and fifteen times the 240-s
# timeout (more with the longer AMIGO search routes) does not fit in the
# 01:00:00 allocation. Naming routes runs only those, which is also what a
# rerun after a fix needs: the results of the routes that already passed stay
# where they are.
# HPCOPT_ASAN_TREE IS REQUIRED in practice: the default tree below
# (2026-09-14/tree_asan) no longer exists. Override the evidence directory
# with HPCOPT_ASAN_EVID.
set -u

TREE=${HPCOPT_ASAN_TREE:-$LUSTRE/lib_hpcopt_runs/2026-09-14/tree_asan}
EVID=${HPCOPT_ASAN_EVID:-$LUSTRE/lib_hpcopt_runs/2026-09-14/p6/asan_seq}
# HPCOPT_ASAN_BIN names a DIFFERENT ASan binary to run over the same fifteen
# routes, leaving $TREE as the tree the inputs, env_vars_export.sh and
# lsan.supp are read from. Task 8.5 uses it to run the CMake-built ASan
# binary (-DHPCOPT_ASAN=ON on the gnu-seq toolchain, which writes into its
# own out-of-tree build directory) against the phase-6 route table without
# a second copy of this script. Unset, the binary is $TREE's own Makefile
# ASan build, the task 6.6 layout (the route table has grown since).
BIN=${HPCOPT_ASAN_BIN:-$TREE/bin/paralleltestbed_CORE_gnu-seq}

# THE ROUTE TABLE AND THE COMMAND LINE, BEFORE ANYTHING IS TOUCHED. It used
# to sit below the module loads, the cd into the tree and the check for the
# binary, so a typo in a route name was only discovered -- and, until this
# commit, not discovered at all -- after the job had set up an environment
# it was never going to use. Refusing an unknown name here costs nothing and
# creates nothing.
# No PEtab route: benchmark_cellcycle_petab_dl.c dlopens the PEtab library with
# RTLD_DEEPBIND, which this gcc's libasan refuses (CheckNoDeepBind: the process
# dies at the dlopen), so the fidesc.gn routes use AMIGO B2 and B4 (plain
# RTLD_GLOBAL), VEP P1 and NIST misra1a.
# name | template | method | solver | finish | id
ROUTES=(
  "ss_f1|inputs/TEMPLATE_BBOB.xml|ScatterSearch|dhc||1"
  "shade_f1|inputs/TEMPLATE_BBOB.xml|shade|||1"
  "shade_f15|inputs/TEMPLATE_BBOB.xml|shade|||15"
  "minlp_dhc|inputs/TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml|ScatterSearch|dhc||1"
  "minlp_misqp|inputs/TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml|ScatterSearch|misqp||1"
  "nfkb_dhc|inputs/TEMPLATE_Nfkb.xml|ScatterSearch|dhc||2"
  "b2_dn2gb|inputs/AMIGO/TEMPLATE_B2_SACESS.xml|ScatterSearch|nl2sol.dn2gb||4"
  "b2_fides|inputs/AMIGO/TEMPLATE_B2_SACESS.xml|ScatterSearch|fides||4"
  "vep_lbfgs|inputs/Python_P1.xml|ScatterSearch|nlopt.LBFGS||1"
  "b2_fidesc|inputs/AMIGO/TEMPLATE_B2_SACESS.xml|ScatterSearch|fidesc||4"
  "b2_fidesc_gn|inputs/AMIGO/TEMPLATE_B2_SACESS.xml|ScatterSearch|fidesc.gn||4"
  "b4_fidesc_gn|inputs/AMIGO/TEMPLATE_B4_SACESS.xml|ScatterSearch|fidesc.gn||6"
  "vep_fidesc|inputs/Python_P1.xml|ScatterSearch|fidesc||1"
  "vep_fidesc_gn|inputs/Python_P1.xml|ScatterSearch|fidesc.gn||1"
  "nist18_fidesc_gn|inputs/nist/nist_18_misra1a.xml|ScatterSearch|fidesc.gn||18"
)
# The two shade routes carry <solver></solver> -- the empty string is in
# hpcopt_local_solvers on purpose: it is what an absent <solver> becomes, and it
# is what turns on the roulette in shade.f90 -- plus <finish> nlopt.SBPLX.
FINISH_ROUTES=" shade_f1 shade_f15 "
# The AMIGO fides-family routes need a budget under which a local search
# starts under ASan (see the header): maxtime SEARCH_MAXTIME, a local search
# at every iteration (n1 = n2 = 1), and a timeout of SEARCH_MAXTIME + 180 s.
# All four together take at most 4 x 540 s = 36 min of the hour.
SEARCH_BUDGET_ROUTES=" b2_fides b2_fidesc b2_fidesc_gn b4_fidesc_gn "
SEARCH_MAXTIME=360
# Empty -> every route. Otherwise the ones named on the command line.
WANTED=" $* "

# A NAME THAT IS NOT A ROUTE IS A TYPO, NOT A REQUEST FOR NOTHING. The loop
# below simply skips what it does not recognise, so `sbatch job_asan_seq.sh
# minlp_msiqp` used to run zero routes, print DONE and exit 0 -- a green
# campaign that measured nothing. Every name is checked against the table
# BEFORE anything runs, and an unknown one ends the job with the list.
UNKNOWN=""
for want in "$@"; do
    found=0
    for R in "${ROUTES[@]}"; do
        [ "${R%%|*}" = "$want" ] && found=1
    done
    [ "$found" = "1" ] || UNKNOWN="$UNKNOWN $want"
done
if [ -n "$UNKNOWN" ]; then
    echo "FATAL: no such route(s):$UNKNOWN"
    echo "known routes:"
    for R in "${ROUTES[@]}"; do echo "    ${R%%|*}"; done
    exit 4
fi


mkdir -p "$EVID/cfg"
# One log per job, so a rerun of a single route does not overwrite the log of
# the campaign that found the reason for the rerun.
LOG=$EVID/job_${SLURM_JOB_ID:-local}.log
: > "$LOG"
exec >>"$LOG" 2>&1

echo "host=$(hostname)  job=${SLURM_JOB_ID:-none}  date=$(date -Is)"
echo "tree=$TREE"
echo "binary=$BIN"

cd "$TREE" || exit 2
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
source env_vars_export.sh
# fidesc's linked backend calls the system OpenBLAS (an OpenMP build), whose
# dsyevr/dgesdd/dgelsd change bits with the thread count: one thread, as in
# every suite block and job that runs fidesc.
export OPENBLAS_NUM_THREADS=1
# pythonNLP embeds CPython: the interpreter has to find the P1..P6 modules and
# libpython3.9.so, exactly as the VEP block of validation/run_all_tests.sh sets
# them up.
export PYTHONPATH=$TREE/benchmarks/python:${PYTHONPATH:-}
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:$LD_LIBRARY_PATH
# ASan reserves a ~20 TB shadow mapping; a virtual-size ulimit would abort it
# before main(). The cgroup RSS limit from --mem-per-cpu is unaffected.
ulimit -v unlimited 2>/dev/null || true
# GCC's libasan symbolizes through llvm-symbolizer when it can find one;
# without it the leak stacks are bare addresses.
S=$(command -v llvm-symbolizer || true)
[ -n "$S" ] && export ASAN_SYMBOLIZER_PATH=$S
echo "symbolizer=${S:-none}"
# LeakSanitizer stops the world with ptrace. Where yama ptrace_scope is not 0
# it dies with "LeakSanitizer has encountered a fatal error" and the run
# produces NO leak report at all -- which in a log reads exactly like a run
# that leaked nothing. The setting is NOT uniform across the compute
# nodes of one cluster: on 2026-09-14 one node gave 0 and another gave a restricted value
# within three minutes of each other. So it is recorded here, and said out
# loud when it makes the leak numbers meaningless.
PTS=$(cat /proc/sys/kernel/yama/ptrace_scope 2>/dev/null || echo unknown)
echo "ptrace_scope=$PTS"
if [ "$PTS" != "0" ]; then
    echo "WARNING: LeakSanitizer cannot stop the world here; the leak totals"
    echo "WARNING: below are ABSENT, not zero. Rerun on a node with ptrace_scope=0."
fi

if [ ! -x "$BIN" ]; then
    echo "FATAL: no ASan binary at $BIN"
    exit 3
fi
echo "md5=$(md5sum "$BIN" | cut -d" " -f1)"
echo "asan_symbols=$(nm "$BIN" 2>/dev/null | grep -c __asan)"

export LSAN_OPTIONS="suppressions=$TREE/validation/lsan.supp"

for R in "${ROUTES[@]}"; do
    NAME=${R%%|*};      REST=${R#*|}
    if [ $# -gt 0 ]; then case "$WANTED" in *" $NAME "*) ;; *) continue ;; esac; fi
    TPL=${REST%%|*};    REST=${REST#*|}
    METHOD=${REST%%|*}; REST=${REST#*|}
    SOLVER=${REST%%|*}; REST=${REST#*|}
    ID=${REST##*|}

    # ONE DIRECTORY PER JOB, NOT ONE PER ROUTE. `rm -rf` here deleted the
    # evidence of the previous campaign the moment a rerun started -- including
    # the run whose leak report was the reason for the rerun, and including a
    # rerun that then died before writing anything of its own. The job id keeps
    # them apart; the run and the rerun that checks its fix are two halves of
    # one piece of evidence and both have to survive.
    OUT=$EVID/${NAME}_${SLURM_JOB_ID:-local}
    mkdir -p "$OUT"
    CFG=$EVID/cfg/$NAME.xml
    MAXT=60; TMO=240
    case "$SEARCH_BUDGET_ROUTES" in
      *" $NAME "*) MAXT=$SEARCH_MAXTIME; TMO=$((SEARCH_MAXTIME + 180)) ;;
    esac

    sed -E \
      -e "s#<method name=\"[^\"]*\">#<method name=\"$METHOD\">#" \
      -e "s#<solver>[^<]*</solver>#<solver>$SOLVER</solver>#" \
      -e "s#<id>[^<]*</id>#<id> $ID </id>#" \
      -e "s#<maxtime>[^<]*</maxtime>#<maxtime> $MAXT </maxtime>#" \
      -e "s#<vtr>[^<]*</vtr>#<vtr> -1e10 </vtr>#" \
      "$TPL" > "$CFG"
    case "$FINISH_ROUTES" in
      *" $NAME "*) sed -i -E "s#<!--finish>[^<]*</finish-->#<finish> nlopt.SBPLX </finish>#" "$CFG" ;;
    esac
    case "$SEARCH_BUDGET_ROUTES" in
      *" $NAME "*) sed -i -E -e "s#<n1>[^<]*</n1>#<n1> 1 </n1>#" -e "s#<n2>[^<]*</n2>#<n2> 1 </n2>#" "$CFG" ;;
    esac

    echo "=================================================================="
    echo "ROUTE $NAME  template=$TPL  method=$METHOD  solver='$SOLVER'  id=$ID"
    grep -oE "<method name=\"[^\"]*\">|<solver>[^<]*</solver>|<finish>[^<]*</finish>|<id>[^<]*</id>|<maxtime>[^<]*</maxtime>|<n1>[^<]*</n1>|<n2>[^<]*</n2>" "$CFG" | tr "\n" " "
    echo
    export ASAN_OPTIONS="detect_leaks=1:log_path=$OUT/asan:abort_on_error=0"
    T0=$SECONDS
    timeout $TMO "$BIN" "$CFG" "$OUT" > "$OUT/stdout.txt" 2> "$OUT/stderr.txt"
    RC=$?
    echo "rc=$RC  wall=$((SECONDS-T0))s"
    echo "asan_files: $(ls "$OUT"/asan.* 2>/dev/null | tr "\n" " ")"
    ERRS=$(cat "$OUT"/asan.* "$OUT/stderr.txt" 2>/dev/null | grep -c "ERROR: AddressSanitizer")
    # LeakSanitizer stops the world with ptrace, and where yama forbids it the
    # run produces NO leak report at all. An empty leak total therefore has
    # THREE causes and they are not the same fact -- the MPI runner already
    # keeps them apart and this one printed "leaked_bytes=" for all three,
    # which reads exactly like "leaked nothing":
    #   LSAN_DIED          LeakSanitizer could not ptrace (yama), no report
    #   ASAN_ABORTED_FIRST an ASan error ended the process before the leak check
    #   NO_REPORT          neither -- killed by the timeout, or the check never
    #                      ran. NOT zero.
    FATAL_LSAN=$(cat "$OUT"/asan.* "$OUT/stderr.txt" 2>/dev/null | grep -c "LeakSanitizer has encountered a fatal error")
    BYTES=$(cat "$OUT"/asan.* "$OUT/stderr.txt" 2>/dev/null | grep -oE "SUMMARY: AddressSanitizer: [0-9]+ byte" | grep -oE "[0-9]+" | head -1)
    if [ -z "$BYTES" ]; then
        if   [ "$FATAL_LSAN" != "0" ]; then BYTES=LSAN_DIED
        elif [ "$ERRS" != "0" ];       then BYTES=ASAN_ABORTED_FIRST
        else                                BYTES=NO_REPORT; fi
        echo "WARNING: route $NAME has NO leak total -- $BYTES, which is not zero"
    fi
    echo "asan_errors=$ERRS  lsan_fatal=$FATAL_LSAN  leaked_bytes=$BYTES"
    # A REFUSED SEARCH IS NOT A CLEAN ROUTE. A fides-family route whose local
    # searches were all refused by the time guard (niter=0, local_evals=0,
    # budget_exhausted=1) ran no solver code under ASan, and job 12444252
    # counted three such routes as clean. The adapter line sits at column 0 of
    # stdout; a search that evaluated at least once has local_evals>=1.
    VERDICT=PASS
    [ "$ERRS" != "0" ] && VERDICT=FAIL
    case "$SOLVER" in
      fidesc*) SPAT='^fidesc gn=[01] .* local_evals=[1-9]' ;;
      fides*)  SPAT='^fides gn=[01] .* local_evals=[1-9]' ;;
      *)       SPAT='' ;;
    esac
    if [ -n "$SPAT" ]; then
        NS=$(grep -cE "$SPAT" "$OUT/stdout.txt" 2>/dev/null)
        echo "searches=${NS:-0}  (stdout lines matching '$SPAT')"
        if [ "${NS:-0}" = "0" ]; then
            echo "NO_SEARCH $NAME"
            VERDICT=FAIL
        fi
    fi
    echo "verdict=$VERDICT  route=$NAME"
    [ "$VERDICT" = "PASS" ] || FAILED="${FAILED:-} $NAME"
done

echo "=================================================================="
echo "failed_routes=${FAILED:- none}"
echo "DONE $(date -Is)"
