#!/bin/bash
# Consolidated test suite for the local-solver derivative work.
# Runs everything that does NOT need the SLURM queue (login node).
# Queue-dependent tests (real-model FD validation, functional convergence)
# are listed in TEST_SUITE.md and driven by their own sbatch scripts.
#
# Usage:  bash validation/run_all_tests.sh     (from anywhere, from a clean
#                                                login shell: every block loads
#                                                its own environment)
# Exit 0 iff every login-node test passes.
set -uo pipefail
cd "$(dirname "$0")"
SELF=$(basename "$0")   # readable from here: the cd above landed in its directory
FAIL=0

# --only <id>[,<id>...] runs just those blocks; --list prints the ids. ctest
# drives the suite this way, one add_test per block -- see the VALIDATION SUITE
# section of CMakeLists.txt. No block is copied for it: the dispatch further
# down cuts the requested one out of THIS file and eval's it, so a block and its
# single-block invocation cannot drift apart. A full run takes no argument and
# behaves exactly as before.
ONLY=""
case "${1:-}" in
    --only) ONLY="${2:-}"
            [ -n "$ONLY" ] || { echo "FATAL: --only needs a block id, e.g. --only 1b"; exit 2; }
            shift 2 ;;
    --list) sed -n 's/^echo " \([0-9a-z]\{1,3\}\)\. .*/\1/p' "$SELF"; exit 0 ;;
    "")     ;;
    *)      echo "FATAL: unknown argument '$1' (try --list)"; exit 2 ;;
esac

# ---------------------------------------------------------------------------
# ENVIRONMENTS. There are two of them and they are mutually exclusive.
#
#   * The login-node gate -- blocks 1 to 1h and block 2 -- is python plus the
#     compilers: pytest and h5py live in ~/.local/lib/python3.10/site-packages,
#     so it needs python/3.10.8, and the unit tests need gcc and gfortran.
#   * Blocks 1i and 3 RUN the CORE binary, which is linked against
#     python/3.9.9, OpenMPI, boost and the parPE Ipopt/HSL tree that
#     env_vars_export.sh puts on LD_LIBRARY_PATH.
#
# Loading either one breaks the other half. With the binary's modules the gate
# dies on "ModuleNotFoundError: No module named 'h5py'", which reads like a
# broken gate rather than a missing module; with python/3.10.8 the binary
# cannot resolve libpython3.9 and block 1i skips itself. Whichever of the two
# the caller happened to load last decided which half of the suite failed, and
# neither half is the one a reader would suspect.
#
# So no block trusts the environment it inherits: each one runs in a subshell
# that loads exactly what it needs and exits with its own verdict, which the
# parent folds into FAIL exactly as before.
# ---------------------------------------------------------------------------

# `module` is an exported shell function here (Lmod), so a plain
# `bash run_all_tests.sh` from a login shell inherits it. A shell that did not
# get it (cron, `env -i`, a container) has to source Lmod's initialisation
# first -- and if that is not possible either, say so once, here, instead of
# letting twelve blocks fail one by one for a reason none of them names.
if ! type module >/dev/null 2>&1; then
    for _init in /usr/share/lmod/lmod/init/bash /etc/profile.d/modules.sh; do
        # shellcheck disable=SC1090
        [ -r "$_init" ] && . "$_init" && break
    done
fi
if ! type module >/dev/null 2>&1; then
    echo "FATAL: 'module' is not available in this shell and neither"
    echo "       /usr/share/lmod/lmod/init/bash nor /etc/profile.d/modules.sh"
    echo "       could be sourced. Every block below loads its own modules, so"
    echo "       there is nothing this script can do without it."
    echo "       Fix: 'source /etc/profile.d/modules.sh', then run this again."
    exit 2
fi

GATE_MODULES="cesga/2020 gcc python/3.10.8"
BIN_MODULES="cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl"
PY39_LIB=/opt/cesga/2020/software/Core/python/3.9.9/lib
MPI_BIN=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin

# The gate environment: compilers + the python that owns pytest and h5py.
# Verified, not assumed -- a `module load` that quietly did nothing would
# otherwise leave every result below talking about a different interpreter.
load_gate_env() {
    # START FROM NOTHING. Loading cesga/2020 on top of an already-loaded stack
    # (openmpi/4.1.1_ft3, boost, imkl, python/3.9.9 with its jupyter modules --
    # exactly what env_vars_export.sh leaves behind, and the CMake configure
    # step requires it) makes the module system re-load cesga/2020, which
    # unloads every dependent in cascade; part-way through, PATH no longer has
    # grep/awk/lscpu, the cascade's own scripts fail, and the load stops after
    # cesga/2020 hwloc -- no gcc, no python/3.10.8, python3 is the system 3.7.
    # That is how `ctest` run from the README's own recipe failed six gate
    # blocks while the same blocks passed from a fresh login shell. A purge
    # first leaves nothing to cascade; it is confined to this block's subshell.
    module purge >/dev/null 2>&1
    module load $GATE_MODULES >/dev/null 2>&1
    case "$(python3 -V 2>&1)" in
        *" 3.10"*) ;;
        *)  echo "FAIL: 'module load $GATE_MODULES' did not give python 3.10;"
            echo "      python3 is $(python3 -V 2>&1). pytest and h5py live in"
            echo "      ~/.local/lib/python3.10/site-packages, so every layer-1"
            echo "      and layer-2 verdict below would be about another python."
            return 1 ;;
    esac
    for _tool in gcc gfortran; do
        if ! command -v "$_tool" >/dev/null 2>&1; then
            echo "FAIL: $_tool is not on PATH after 'module load $GATE_MODULES'"
            return 1
        fi
    done
    return 0
}

# The CORE binary's own runtime, by the same recipe as
# validation/test_mpi_requests.sh and the audit job scripts: the modules, then
# env_vars_export.sh (boost, the parPE Ipopt/HSL libraries, python/3.9.9), then
# the python 3.9.9 library path the benchmarks dlopen. The PATH prepend goes
# BEFORE the source so that whichever OpenMPI env_vars_export.sh loads still
# wins; it is only a fallback for the case where that module load fails.
load_binary_env() {
    module load $BIN_MODULES >/dev/null 2>&1
    export PATH=$MPI_BIN:$PATH
    # env_vars_export.sh appends to PKG_CONFIG_PATH and LD_LIBRARY_PATH without
    # a default for either, so it must not be read under `set -u`.
    set +u
    # shellcheck disable=SC1091
    . ../env_vars_export.sh >/dev/null 2>&1
    set -u
    export LD_LIBRARY_PATH=$PY39_LIB:${LD_LIBRARY_PATH:-}

    # VERIFIED, not assumed -- the same rule load_gate_env already follows, and
    # for the same reason. This function used to return 0 unconditionally, so a
    # `module load` that quietly did nothing, an env_vars_export.sh that moved,
    # or a python/3.9.9 installation withdrawn from /opt showed up as block 1i
    # SKIPPING ITSELF ("the CORE binary cannot resolve its shared libraries")
    # and block 3 failing on a missing library -- two messages that describe a
    # symptom and name neither the environment nor which part of it is absent.
    # The callers are `load_binary_env || exit 1`, so a broken environment ends
    # the block instead of producing a verdict about the wrong interpreter.
    case "$(python3 -V 2>&1)" in
        *" 3.9"*) ;;
        *)  echo "FAIL: binary environment -- 'module load $BIN_MODULES' plus"
            echo "      env_vars_export.sh did not give python 3.9; python3 is"
            echo "      $(python3 -V 2>&1). The CORE binary is linked against"
            echo "      libpython3.9, so the blocks that run it cannot work here."
            return 1 ;;
    esac
    if [ ! -r "$PY39_LIB/libpython3.9.so.1.0" ]; then
        echo "FAIL: binary environment -- $PY39_LIB/libpython3.9.so.1.0 is not"
        echo "      readable. It is what the benchmarks dlopen and what"
        echo "      LD_LIBRARY_PATH was just pointed at; without it every run of"
        echo "      the CORE binary dies before its first evaluation."
        return 1
    fi
    # And the binary itself, if it is built: every remaining library has to
    # resolve. From the REPO ROOT, because lib/misqp/gnu/libmisqp.so is on a
    # relative rpath and resolves nowhere else -- which is the one thing about
    # this environment that is a property of the working directory rather than
    # of the modules.
    if [ -f ../bin/paralleltestbed_CORE ]; then
        _missing=$( cd .. && ldd bin/paralleltestbed_CORE 2>/dev/null | grep 'not found' )
        if [ -n "$_missing" ]; then
            echo "FAIL: binary environment -- bin/paralleltestbed_CORE cannot resolve:"
            echo "$_missing" | sed 's/^/      /'
            return 1
        fi
    fi
    return 0
}

# The MPI CORE binary a block runs under mpirun (1cc, 1cd, 1me, 1mh):
# $HPCOPT_MPI_BIN; else $HPCOPT_BIN when it is an MPI build (ctest of a gnu-mpi
# CMake tree hands its own binary over that way, and registers 1me and 1mh with
# the binary as a required file); else ../bin/paralleltestbed_CORE. The path is
# made absolute, because the runs start from the repository root (cwd-relative
# libraries). Called from validation/ with the binary environment loaded, so
# that ldd resolves libmpi.
pick_mpi_bin() {
    local _b=${HPCOPT_MPI_BIN:-}
    if [ -z "$_b" ] && [ -n "${HPCOPT_BIN:-}" ] && ldd "$HPCOPT_BIN" 2>/dev/null | grep -q libmpi; then
        _b=$HPCOPT_BIN
    fi
    [ -n "$_b" ] || _b=$(cd .. && pwd)/bin/paralleltestbed_CORE
    case "$_b" in /*) ;; *) _b="$PWD/$_b" ;; esac
    echo "$_b"
}

# OPEN MPI'S SESSION DIRECTORY GOES TO NODE-LOCAL DISK, whatever TMPDIR says.
# The house rule puts the suite's TMPDIR on Lustre. Each mpirun's session
# directory would follow it, and with it the PMIx shared-memory segments that
# every rank maps inside MPI_Init. On a loaded login node a launch through Lustre
# now and then dies in MPI_Init: "OPAL ERROR: Unreachable in file
# pmix3x_client.c", rc 141. Full suites lost one mpirun each this way: hyper in
# block 1om, CeSS in block 1or. ompi_session_dir.sh exports
# OMPI_MCA_orte_tmpdir_base=/tmp unless the caller or a SLURM job already
# decided, and sets OMPI_TMPDIR_ORIGIN to say which. Its header has the
# numbers. It runs here, before the --only dispatch, so a full run, --only and
# the suite_* ctest cases all get it. Block 1ms checks on a real launch that the
# setting holds.
# shellcheck disable=SC1091
. ./ompi_session_dir.sh

# COMPONENTS A TREE MAY LACK. The public snapshot of this repository leaves out
# what may not be redistributed (README.md, "Components not included in the
# public repository"): the libAMIGO kernel and SRES that B1-B6 are built from,
# the VEP data, the PLANG PEtab problems, and the result fixtures of runs on
# them. A block -- or the part of one -- that needs one of them asks
# have_component first. When the component is absent, skip_component prints
# "SKIP: <component> not in this tree", logs the skip and passes; the summary
# at the end counts them. When the component is present the block runs exactly
# as it always did. Presence is decided by the component's own files, never by
# something a build makes, so a missing build product is still a failure, not
# a skip. HPCOPT_SUITE_REQUIRE_ALL=1 turns every such skip into a FAIL: a full
# tree's gate runs that way, so no component can go missing there unnoticed.
component_path() {
    case "$1" in
        "libAMIGO kernel")       echo ../benchmarks/systemsBiology/biopredynbench-main/source/lib/libAMIGO/src/src_amigo ;;
        "VEP data")              echo ../benchmarks/python/ExperimentalData ;;
        "PLANG problems")        echo ../benchmarks/systemsBiology/lib_cell_cycle_petab/source/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise ;;
        "AMIGO result fixtures") echo fixtures/amigo ;;
        *)                       echo "/nonexistent: unknown component '$1'" ;;
    esac
}
have_component() { [ -e "$(component_path "$1")" ]; }
# skip_component <component> [part]: 0 = skipped (logged), 1 = may not be skipped.
# "part" marks a skip of one check inside a block whose other checks still ran.
skip_component() {
    if [ "${HPCOPT_SUITE_REQUIRE_ALL:-0}" = 1 ]; then
        echo "FAIL: $1 not in this tree ($(component_path "$1") is missing), and HPCOPT_SUITE_REQUIRE_ALL=1"
        return 1
    fi
    echo "SKIP: $1 not in this tree"
    echo "${2:-block} $1" >> "$HPCOPT_SUITE_SKIPS"
    return 0
}
# The skip log is shared by every block's subshell (and by test_output_manifest.py).
_SKIPS_OWN=0
if [ -z "${HPCOPT_SUITE_SKIPS:-}" ]; then
    HPCOPT_SUITE_SKIPS=$(mktemp "${TMPDIR:-/tmp}/suite_skips.XXXXXX") || { echo "FATAL: mktemp"; exit 2; }
    _SKIPS_OWN=1
fi
export HPCOPT_SUITE_SKIPS

# --only dispatch. Every block below opens with a banner of '=' signs and a
# line naming its id, so the block asked for is cut out with awk -- from its
# banner to the line before the next block's -- and run here with eval. Same
# text, same helpers, same FAIL accounting as a full run; the only thing that
# changes is which blocks execute. Nothing is reimplemented, so a block cannot
# be green under ctest and red under a full run.
if [ -n "$ONLY" ]; then
    _all_skipped=1
    for _b in $(echo "$ONLY" | tr ',' ' '); do
        _body=$(awk -v b="$_b" '
            { L[NR] = $0 }
            END {
                for (i = 1; i <= NR; i++)
                    if (L[i] ~ "^echo \" " b "[.] ") { s = i - 1; break }
                if (!s) exit 1
                e = NR
                for (i = s; i <= NR; i++) {
                    if (L[i] ~ /^echo "=+"$/ && ++n == 3) { e = i - 1; break }
                    if (i > s && L[i] ~ /^if \[ "\$FAIL" -eq 0 \]; then$/) { e = i - 1; break }
                }
                for (i = s; i <= e; i++) print L[i]
            }' "$SELF") || {
            echo "FATAL: $SELF has no block '$_b' (try --list)"; exit 2; }
        _n0=$(grep -c '^block ' "$HPCOPT_SUITE_SKIPS")
        eval "$_body"
        [ "$(grep -c '^block ' "$HPCOPT_SUITE_SKIPS")" -gt "$_n0" ] || _all_skipped=0
    done
    [ "$_SKIPS_OWN" = 1 ] && rm -f "$HPCOPT_SUITE_SKIPS"
    echo
    if [ "$FAIL" -ne 0 ]; then
        echo ">>> BLOCK(S) $ONLY: FAILURES (see above)"
    elif [ "$_all_skipped" = 1 ]; then
        # 77 is the SKIP_RETURN_CODE of the suite_* ctest cases: "not run", not "passed"
        echo ">>> BLOCK(S) $ONLY: SKIPPED (a component not in this tree, see SKIP above)"
        exit 77
    else
        echo ">>> BLOCK(S) $ONLY: ALL GREEN"
    fi
    exit $FAIL
fi

echo "==================================================================="
echo " 1. UNIT TESTS  (validators on synthetic closed-form problems)"
echo "==================================================================="
( FAIL=0; load_gate_env || exit 1
python3 -m pytest tests/unit -q || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1b. LOCAL-SOLVER BUDGET CLOCK  (start mark vs the clock it is read with)"
echo "==================================================================="
( FAIL=0; load_gate_env || exit 1
# THE TWO FUNCTIONS THAT SAY HOW MANY RANKS EVALUATE, extracted VERBATIM from
# src/method_module/structure_paralleltestbed.c into a translation unit of
# their own. Linking that whole file would drag in the GSL and the input layer;
# a COPY of the decision table would stay green while the shipped one rotted.
# Both tests below link this object, so both are talking about the shipped
# evaluating_processes and nothing else.
EVD=$(mktemp -d)
: > "$EVD"/eval_ranks.inc
for sig in "int getnumversion(experiment_total *exptotal){" \
           "int evaluating_processes(experiment_total *exp) {"; do
    awk -v s="$sig" '
        index($0, s) == 1 { p = 1 }
        p                 { print }
        p && $0 == "}"    { p = 0 }
    ' ../src/method_module/structure_paralleltestbed.c >> "$EVD"/eval_ranks.inc
    echo "" >> "$EVD"/eval_ranks.inc
done
{ echo '#include <stdio.h>'; echo '#include <string.h>'
  echo '#include <structure_paralleltestbed.h>'
  cat "$EVD"/eval_ranks.inc; } > "$EVD"/eval_ranks.c
GATE_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized"
if [ "$(grep -c '^}' "$EVD"/eval_ranks.inc)" -ne 2 ]; then
    echo "FAIL: getnumversion/evaluating_processes not found in structure_paralleltestbed.c"
    FAIL=1
fi
# No -DMPI2 on purpose: this is the sequential build, where nobody used to write
# execution.initTIME and every local search measured against uninitialised heap.
# -fopenmp, as every real build compiles ls_budget.c: case 14c drives the
# evaluation bound of saCeSS and COSHADE from an OpenMP team.
if gcc -O0 -fopenmp -o "${TMPDIR:-/tmp}/test_ls_budget_clock" test_ls_budget_clock.c \
       ../src/method_module/ls_budget.c "$EVD"/eval_ranks.c $GATE_INC -lm 2>/dev/null; then
    "${TMPDIR:-/tmp}/test_ls_budget_clock" || FAIL=1
else
    echo "FAIL: test_ls_budget_clock.c did not build"; FAIL=1
fi
# THE DERIVATIVE EVALUATIONS ASK THE TIME GUARD FIRST. Each function of
# localsolvers.c that hands the objective an evaluation computing derivatives --
# calcj_ (NL2SOL's Jacobian), fides_eval_cb (fides' derivatives),
# fidesc_eval_full (fidesc's derivatives), and fitnessfunction_nlopt
# (nlopt.LBFGS and VAR1) -- asks ls_budget_deriv_refuse before its objective call
# and records the length with ls_budget_deriv_done after it:
# test_ls_budget_clock.c case 12 holds what they ask, block 1nl calcj_ end to
# end, block 1fc fidesc_eval_full.
for fn in calcj_ fides_eval_cb fidesc_eval_full fitnessfunction_nlopt; do
    if awk -v f="$fn" '
        /^[A-Za-z].*\(/ && !/;[ \t]*$/ { s = $0; sub(/\(.*/, "", s); n = split(s, w, /[ \t*]+/); cur = w[n] }
        /^\}/ { cur = "" }
        cur == f && /ls_budget_deriv_refuse\(/ && !r { r = NR }
        cur == f && /fitnessfunction\(|->func\(/ && !c { c = NR }
        cur == f && /ls_budget_deriv_done\(/ && !d { d = NR }
        END { exit !(r && c && d && r < c && c < d) }' ../src/method_module/localsolvers.c; then
        echo "ok  : $fn asks ls_budget_deriv_refuse before its objective call and records the length after it"
    else
        echo "FAIL: $fn does not ask ls_budget_deriv_refuse before its objective call and ls_budget_deriv_done after it"; FAIL=1
    fi
done
# ...and fidesc's cost-only evaluation asks the evaluation guard before its
# objective call and nothing of the derivative guard: it computes no derivative.
if awk '
    /^[A-Za-z].*\(/ && !/;[ \t]*$/ { s = $0; sub(/\(.*/, "", s); n = split(s, w, /[ \t*]+/); cur = w[n] }
    /^\}/ { cur = "" }
    cur == "fidesc_eval_cost" && /ls_budget_stop\(/ && !s1 { s1 = NR }
    cur == "fidesc_eval_cost" && /fitnessfunction\(|->func\(/ && !c { c = NR }
    cur == "fidesc_eval_cost" && /ls_budget_deriv_(refuse|done)\(/ { d = 1 }
    END { exit !(s1 && c && s1 < c && !d) }' ../src/method_module/localsolvers.c; then
    echo "ok  : fidesc_eval_cost asks ls_budget_stop before its objective call and no derivative guard"
else
    echo "FAIL: fidesc_eval_cost does not ask ls_budget_stop before its objective call, or asks a derivative guard"; FAIL=1
fi
# THE EVALUATION THAT ENDS A LOCAL SEARCH. Both places that hand a search's
# result to the method -- ssm_local_filters (localsolver.f90) and the final
# refinement (finalize_algorithm) -- arm the guard's end-of-search exemption
# (case 11 above) as the statement right before that evaluation.
narm=0
for spec in "../src/method_module_fortran/eSS/localsolvers/localsolver.f90:ssm_local_filters" \
            "../src/method_module_fortran/eSS/scattersearchfunctions.f90:finalize_algorithm"; do
    f=${spec%%:*}; r=${spec##*:}
    if awk -v s="$r" '
          (!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*[(]") { p = 1 }
          p && !/^[ \t]*!/ && /call_local_solver\(/ { ls = 1 }
          p && ls && /^[ \t]*outfunct = ssm_evalfc\(/ { ok = (last ~ /^[ \t]*CALL lsbudgetendofsearch\(\)[ \t]*$/); exit }
          p && !/^[ \t]*!/ && !/^[ \t]*$/ { last = $0 }
          END { exit !ok }' "$f"; then
        narm=$((narm + 1))
    else
        echo "FAIL: $r ($(basename "$f")): the evaluation after call_local_solver is not armed by CALL lsbudgetendofsearch()"; FAIL=1
    fi
done
[ "$narm" = 2 ] && echo "ok  : the two evaluations that end a local search (ssm_local_filters, finalize_algorithm) arm the end-of-search exemption"
# THE EVALUATION BOUND OF saCeSS AND COSHADE (test_ls_budget_clock.c case 14
# holds what the gate does; these hold where it is opened and closed).
#   * The final refinement is ungated: in sacess.f90 and coshade.f90 the last
#     statement before each CALL finalize_algorithm( closes the bound when the
#     run stopped (budgetcountclose), so it keeps its whole <evalmax>.
#   * The bound opens after the initial population, which is never cut: CALL
#     budgetcountopen( once in each file, after the last init call (saCeSS's
#     calc_init_solt_and_refset_global; COSHADE's last broadcast of the
#     population, cooperativebcastelement of X0mat) and before the main loop;
#     nowhere else.
#   * Every new entry is gated: budgetcountopen/close/holding are called from
#     sacess.f90, coshade.f90 and adapt_slave only, their C bodies from the
#     Fortran shims only, and budget_count_gate from budget_global_exhausted
#     only, under c_gate_on.
#   * R12: adapt_slave asks the master for no adaptation while the bound holds
#     the worker (budgetcountholding() in its request condition).
FE=../src/method_module_fortran/eSS
nclose=0
for f in sacess.f90 coshade.f90; do
    if awk '
          /^[ \t]*CALL finalize_algorithm\(/ { n++; if (last ~ /^[ \t]*if \(common_vars%fin \.GT\. 0\) CALL budgetcountclose\(common_vars%nfuneval\)[ \t]*$/) k++ }
          !/^[ \t]*!/ && !/^[ \t]*$/ { last = $0 }
          END { exit !(n >= 1 && k == n) }' "$FE/$f"; then
        nclose=$((nclose + 1))
    else
        echo "FAIL: $f: the statement before a CALL finalize_algorithm( is not 'if (common_vars%fin .GT. 0) CALL budgetcountclose(common_vars%nfuneval)'"; FAIL=1
    fi
done
[ "$nclose" = 2 ] && echo "ok  : saCeSS and COSHADE close the evaluation bound as the statement before the final refinement"
nopen=0
for spec in "sacess.f90:CALL calc_init_solt_and_refset_global[(]" \
            "coshade.f90:CALL cooperativebcastelement[(]exp1, X0mat,"; do
    f=${spec%%:*}; anc=${spec#*:}
    if awk -v anc="$anc" '
          /^[ \t]*!/ { next }
          $0 ~ anc { na++; at[na] = NR }
          /CALL budgetcountopen\(/ { no++; o = NR }
          /^[ \t]*do while \(common_vars%out_solver \.EQ\. 0\)/ && !l { l = NR }
          END {
              good = (no == 1 && na >= 1 && at[1] < o && l > o)
              for (i = 1; i <= na; i++) if (at[i] > o && at[i] < l) good = 0
              exit !good }' "$FE/$f"; then
        nopen=$((nopen + 1))
    else
        echo "FAIL: $f: CALL budgetcountopen( is not there exactly once, after the last init call and before the main loop"; FAIL=1
    fi
done
others=$(grep -rl --include='*.f90' --include='*.F90' --include='*.f' --include='*.c' --include='*.cpp' \
         -e 'budgetcountopen' ../src | grep -v -e '/eSS/sacess\.f90$' -e '/eSS/coshade\.f90$' -e '/ls_budget\.c$')
if [ "$nopen" = 2 ] && [ -z "$others" ]; then
    echo "ok  : saCeSS and COSHADE open the evaluation bound once, after the initial population, and nothing else does"
elif [ -n "$others" ]; then
    echo "FAIL: budgetcountopen named outside sacess.f90, coshade.f90 and ls_budget.c: $others"; FAIL=1
fi
bad=$(grep -rn --include='*.f90' --include='*.F90' --include='*.f' -i -e 'budgetcount\(open\|close\|holding\)' ../src \
      | grep -v -i -e '^[^:]*:[0-9]*:[ \t]*!' \
      | grep -v -e '/eSS/sacess\.f90:' -e '/eSS/coshade\.f90:' -e '/eSS/parallelscattersearchfunctions\.f90:')
psf=$(awk '
          /^[ \t]*!/ { next }
          tolower($0) ~ /^[ \t]*(recursive[ \t]+)?subroutine[ \t]+/ { s = tolower($0); sub(/^[ \t]*(recursive[ \t]+)?subroutine[ \t]+/, "", s); sub(/[ \t(].*/, "", s); cur = s }
          /budgetcount(open|close|holding)/ && cur != "adapt_slave" { print FILENAME ":" NR ": " $0 }' \
          "$FE/parallelscattersearchfunctions.f90")
cbad=$(grep -rn --include='*.c' --include='*.cpp' --include='*.h' -e 'budget_count_\(open\|close\|holding\)[ \t]*(' ../src ../include \
       | grep -v -e '/ls_budget\.c:' -e '/ls_budget\.h:')
gate=$(awk '
          /^[A-Za-z].*\(/ && !/;[ \t]*$/ { s = $0; sub(/\(.*/, "", s); n = split(s, w, /[ \t*]+/); cur = w[n] }
          /^\}/ { cur = "" }
          /budget_count_gate\(/ && !/^static/ { calls++; if (cur == "budget_global_exhausted" && prev ~ /if \(c_gate_on && !g_latched\)/) good++ }
          !/^[ \t]*$/ { prev = $0 }
          END { print calls + 0, good + 0 }' ../src/method_module/ls_budget.c)
if [ -z "$bad" ] && [ -z "$psf" ] && [ -z "$cbad" ] && [ "$gate" = "1 1" ]; then
    echo "ok  : budgetcountopen/close/holding are called from sacess.f90, coshade.f90 and adapt_slave only, and the gate from budget_global_exhausted only, under c_gate_on"
else
    [ -n "$bad" ] && { echo "FAIL: budgetcountopen/close/holding called outside sacess.f90, coshade.f90 and adapt_slave:"; echo "$bad" | sed 's/^/      /'; }
    [ -n "$psf" ] && { echo "FAIL: budgetcountopen/close/holding in parallelscattersearchfunctions.f90 outside adapt_slave:"; echo "$psf" | sed 's/^/      /'; }
    [ -n "$cbad" ] && { echo "FAIL: budget_count_open/close/holding called outside ls_budget.c:"; echo "$cbad" | sed 's/^/      /'; }
    [ "$gate" = "1 1" ] || echo "FAIL: budget_count_gate is called $gate (calls, of which from budget_global_exhausted under c_gate_on): want 1 1"
    FAIL=1
fi
if awk '
      /^[ \t]*!/ { next }
      tolower($0) ~ /^[ \t]*(recursive[ \t]+)?subroutine[ \t]+adapt_slave[ \t(]/ { p = 1 }
      p && /^[ \t]*if \(\(pending_adaptation \.EQ\. 0\)/ { ok = ($0 ~ /budgetcountholding\(\)/); exit }
      END { exit !ok }' "$FE/parallelscattersearchfunctions.f90"; then
    echo "ok  : adapt_slave asks the master for no adaptation while the evaluation bound holds the worker"
else
    echo "FAIL: adapt_slave's adaptation request does not test budgetcountholding()"; FAIL=1
fi
# WHO TRIPS. The stop test of saCeSS and COSHADE (asynchronousstoppingcriteriaess_)
# applies the one trip rule, budget_count_trips, which leaves out a follower of
# the bound (R6) and a crosser that heard a lower-ranked one (R10). Case 14 (b,
# i, l, m) holds what the function answers and block 1bt's harness calls the
# same function, so 1bt's T == 1 checks hold the rule that ships; this holds
# that the stop test still asks it: the evals_reached statement of its
# total_run branch calls budget_count_trips(total, ...).
PFC=../src/method_module/eSS/parallel_functions_cooperative_eSS.c
if awk '
      /^void asynchronousstoppingcriteriaess_\(/ { f = 1 }
      f && /^\}/ { f = 0 }
      f && /^[ \t]*if \(total_run\) \{/ { b = 1; next }
      f && b && /^[ \t]*evals_reached[ \t]*=/ { inst = 1; st = "" }
      inst { st = st " " $0; if ($0 ~ /;/) { inst = 0; b = 0; n++; if (st ~ /=[ \t]*budget_count_trips\(total,/) k++ } }
      END { exit !(n == 1 && k == 1) }' "$PFC"; then
    echo "ok  : the stop test of saCeSS and COSHADE trips through budget_count_trips (no follower trips)"
else
    echo "FAIL: asynchronousstoppingcriteriaess_: the evals_reached statement of its total_run branch does not call budget_count_trips(total, ...)"; FAIL=1
fi
# A WORKER THE RUN HAS LEFT BEHIND. Case 14q holds what the gate does with the
# stop probe and block 1bt (16) holds it on real ranks; this holds that the
# probe the binary runs is wired: initcooperativestoppingcriteriaess_ registers
# budget_stop_probe (peer_stop_arrived) after it posts the tag-200 receives,
# finalizecooperativestoppingcriteriaess_ clears it before it frees them, and
# ls_budget.c's gate_refresh and budgetcountsyncview_ ask it (peer_stopped).
if awk '
      /^void initcooperativestoppingcriteriaess_\(/ { f = 1 }
      /^void finalizecooperativestoppingcriteriaess_\(/ { z = 1 }
      (f || z) && /^\}/ { f = 0; z = 0 }
      f && /MPI_Irecv\(/ { irecv = NR }
      f && /budget_count_stop_probe\(budget_stop_probe, exp1\)/ { reg = NR }
      z && /budget_count_stop_probe\(NULL, NULL\)/ { clr = NR }
      z && /free\(exp1\[0\]\.execution\.request_recept\)/ { fr = NR }
      /return peer_stop_arrived\(\(experiment_total \*\) exp\);/ { cb = 1 }
      END { exit !(irecv && reg > irecv && clr && fr > clr && cb) }' "$PFC" && \
   [ "$(awk '/^static int gate_refresh\(/ { f = 1 } f && /^\}/ { f = 0 }
             f && /peer_stopped\(\)/ { n++ } END { print n + 0 }' ../src/method_module/ls_budget.c)" = 1 ] && \
   [ "$(awk '/^long budgetcountsyncview_\(/ { f = 1 } f && /^\}/ { f = 0 }
             f && /peer_stopped\(\)/ { n++ } END { print n + 0 }' ../src/method_module/ls_budget.c)" = 1 ]; then
    echo "ok  : the evaluation bound's stop probe is registered with the stop receives, cleared before they are freed, and asked by the gate's refresh and before a local search"
else
    echo "FAIL: the stop probe (budget_count_stop_probe / budget_stop_probe / peer_stopped) is not wired as A WORKER THE RUN HAS LEFT BEHIND says"; FAIL=1
fi
# ONE MEANING FOR <maxevaluation>: the total REAL evaluations across the ranks
# that make them. The four cooperative stop sites and the global budget guard
# both used to multiply a per-rank count by NPROC, and on saCeSS, hyper, saCDE
# and coshade rank 0 runs asynchronous_master_acess and never calls the
# objective -- so the estimate was NPROC/(NPROC-1) too large and the budget was
# under-spent by that factor. Every method, at NPROC 1 to 4.
if gcc -O0 -o "$EVD"/test_evaluating_ranks test_evaluating_ranks.c \
       "$EVD"/eval_ranks.c $GATE_INC -lm 2>/dev/null; then
    "$EVD"/test_evaluating_ranks || FAIL=1
else
    echo "FAIL: test_evaluating_ranks.c did not build"; FAIL=1
fi
# COSHADE initial population (phase 11, Task 1): Sobol / opposition / uniform
# columns, block Sobol above 40 dims, determinism per seed. Links the shipped
# init_population.c against the vendored GSL, no MPI.
if gcc -O0 -o "$EVD"/test_init_population test_init_population.c \
       ../src/method_module/init_population.c ../src/method_module/sampling_space.c $GATE_INC \
       -I../lib/gsl-1.14/include -L../lib/gsl-1.14/lib -lgsl -lgslcblas -lm 2>/dev/null; then
    "$EVD"/test_init_population || FAIL=1
else
    echo "FAIL: test_init_population.c did not build"; FAIL=1
fi
# COSHADE block dispatch (phase 11, Task 5): head blocks, tail rows, every row once.
if gcc -O0 -o "$EVD"/test_coshade_dispatch test_coshade_dispatch.c \
       ../src/method_module/eSS/coshade_collective.c $GATE_INC -lm 2>/dev/null; then
    "$EVD"/test_coshade_dispatch || FAIL=1
else
    echo "FAIL: test_coshade_dispatch.c did not build"; FAIL=1
fi
# THE RUN'S DEADLINE REACHES AN EVALUATION IN PROGRESS (case 13 above holds the
# question itself): execute_Solver arms it before the method and disarms it after,
# and amigo_dl_open hands it to libAMIGObench.so's amigo_set_time_guard, which
# every CVODES solve asks (block 3t, end to end).
if awk '
    /^int  *execute_Solver\(/ { p = 1 }
    p && /^}/ { p = 0 }
    p && /ls_budget_deadline_arm\(/ && !a { a = NR }
    p && /execute_(parallel|serial)_solver\(/ { if (!f) f = NR; l = NR }
    p && /ls_budget_deadline_disarm\(/ && !d { d = NR }
    END { exit !(a && f && d && a < f && l < d) }' ../src/method_module/solversinterface.c; then
    echo "ok  : execute_Solver arms the run's deadline before the method and disarms it after"
else
    echo "FAIL: execute_Solver does not arm ls_budget_deadline_arm before the method and ls_budget_deadline_disarm after it"; FAIL=1
fi
if grep -q 'dlsym(g_handle, "amigo_set_time_guard")' ../src/method_module/benchmark_amigo_dl.c &&
   grep -q 'set_guard(ls_budget_deadline_passed)' ../src/method_module/benchmark_amigo_dl.c; then
    echo "ok  : amigo_dl_open hands libAMIGObench.so's amigo_set_time_guard the run's deadline"
else
    echo "FAIL: amigo_dl_open does not hand amigo_set_time_guard ls_budget_deadline_passed"; FAIL=1
fi
rm -rf "$EVD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1ms. OPEN MPI'S SESSION DIRECTORY  (node-local, not under TMPDIR;"
echo "     needs mpirun, not the CORE binary, ~10 s)"
echo "==================================================================="
# Every block that launches mpirun depends on ompi_session_dir.sh, sourced near
# the top of this script. Open MPI's session directory, with the PMIx
# shared-memory segments that the ranks map inside MPI_Init, goes under
# OMPI_MCA_orte_tmpdir_base, on node-local disk, and not under the suite's
# TMPDIR, which is on Lustre.
#
# The block first asks the file system: the base must not be on Lustre or on
# another network file system. A value the caller set is checked the same way.
#
# Then each rank of a 2-rank launch reports, while the job is still alive:
#   - where Open MPI put its session directory (OMPI_FILE_LOCATION);
#   - where the PMIx server keeps its files (PMIX_SERVER_TMPDIR);
#   - what exists under the TMPDIR it was launched with.
# Both directories must be under the base, and nothing at all may be under
# TMPDIR.
#
# A control launch then drops the variable for one mpirun and gives it a TMPDIR
# of its own. That TMPDIR is under the base, so the control does not go through
# Lustre either. Its session directory must land under that TMPDIR. This shows
# that the variable is what moves the directory, and that the checks above can
# fail.
#
# Inside a SLURM job the helper leaves the variable alone (TMPDIR is the node's
# local scratch there), and so does this block.
( FAIL=0; load_binary_env || exit 1
MSD=$(mktemp -d); _ctl=""
# the work directory and the control's directory under the base go, however the block ends
trap 'rm -rf "$MSD" ${_ctl:+"$_ctl"}' EXIT
trap 'exit 1' INT TERM
# The base the launches use: orte_tmpdir_base, or the caller's orte_local_tmpdir_base.
# Open MPI joins the base and ompi.* with a plain '/', so a base of "/tmp/" gives
# "/tmp//ompi.*". Both sides are compared with repeated slashes squeezed.
_var=OMPI_MCA_orte_tmpdir_base
if [ -z "${OMPI_MCA_orte_tmpdir_base:-}" ] && [ -n "${OMPI_MCA_orte_local_tmpdir_base:-}" ]; then
    _var=OMPI_MCA_orte_local_tmpdir_base
fi
_base=$(printf '%s\n' "${!_var:-}" | tr -s /)
_base=${_base%/}
# Lines of $1 tagged $2, and how many of them start with the prefix $3, after
# squeezing repeated slashes. awk index, not a regex: a path may contain dots.
ms_count() { awk -v t="$2 " -v p="$3" '{ gsub(/\/+/, "/") }
                                        index($0, t) == 1 { n++; if (index(substr($0, length(t) + 1), p) == 1) k++ }
                                        END { printf "%d %d\n", n, k }' "$1"; }
# What each rank prints. Single quotes: the variables are the rank's own.
MS_PROBE='printf "loc %s\n" "${OMPI_FILE_LOCATION:-}"; printf "pmix %s\n" "${PMIX_SERVER_TMPDIR:-}"; find "$TMPDIR" -mindepth 1 | sed "s/^/under-tmpdir /"'
echo "info: $_var=${_base:-<unset>} ($OMPI_TMPDIR_ORIGIN); TMPDIR=${TMPDIR:-<unset>}"
if ! command -v mpirun >/dev/null 2>&1; then
    echo "FAIL: mpirun is not on PATH in the binary environment"; FAIL=1
elif [ -z "$_base" ] && [ "${OMPI_TMPDIR_ORIGIN#left alone: }" != "$OMPI_TMPDIR_ORIGIN" ]; then
    echo "SKIP: Open MPI's session directory was $OMPI_TMPDIR_ORIGIN; this block checks"
    echo "      orte_tmpdir_base and orte_local_tmpdir_base, and neither is set"
elif [ -z "$_base" ]; then
    echo "FAIL: OMPI_MCA_orte_tmpdir_base is not set ($OMPI_TMPDIR_ORIGIN), so every mpirun"
    echo "      of this suite starts up through the session directory under TMPDIR"; FAIL=1
else
    _fst=$(stat -f -c %T "$_base" 2>/dev/null)
    case "$_fst" in
        "")  echo "FAIL: stat -f cannot read $_base, the base of Open MPI's session directory"; FAIL=1 ;;
        lustre|nfs*|gpfs|beegfs|cifs|smb*)
             echo "FAIL: $_var=$_base is on $_fst, a network file system: every"
             echo "      mpirun of this suite starts up through it ($OMPI_TMPDIR_ORIGIN)"; FAIL=1 ;;
        *)   echo "ok  : the base $_base is on $_fst, not on a network file system" ;;
    esac
    mkdir -p "$MSD/tmpdir"
    # < /dev/null: mpirun forwards stdin to rank 0.
    TMPDIR="$MSD/tmpdir" timeout 60 mpirun -np 2 --oversubscribe sh -c "$MS_PROBE" \
        < /dev/null > "$MSD/main.log" 2>&1
    rc=$?
    if [ "$rc" -ne 0 ]; then
        echo "FAIL: the 2-rank probe launch came back rc=$rc"
        head -5 "$MSD/main.log" | cut -c1-160 | sed 's/^/      /'; FAIL=1
    else
        read -r n k <<< "$(ms_count "$MSD/main.log" loc "$_base/ompi.")"
        if [ "$n" -eq 2 ] && [ "$k" -eq 2 ]; then
            echo "ok  : both ranks' session directory is under $_base/ompi.*"
        else
            echo "FAIL: $k of $n ranks have their session directory under $_base/ompi.*:"
            grep '^loc ' "$MSD/main.log" | cut -c1-200 | sed 's/^/      /'; FAIL=1
        fi
        read -r n k <<< "$(ms_count "$MSD/main.log" pmix "$_base/ompi.")"
        if [ "$n" -eq 2 ] && [ "$k" -eq 2 ]; then
            echo "ok  : the PMIx server directory (PMIX_SERVER_TMPDIR) is under $_base/ompi.*"
        else
            echo "FAIL: $k of $n ranks see PMIX_SERVER_TMPDIR under $_base/ompi.*:"
            grep '^pmix ' "$MSD/main.log" | cut -c1-200 | sed 's/^/      /'; FAIL=1
        fi
        _under=$(grep -c '^under-tmpdir ' "$MSD/main.log")
        if [ "$_under" -eq 0 ]; then
            echo "ok  : nothing under the launch's TMPDIR while the job runs"
        else
            echo "FAIL: $_under entries under the launch's TMPDIR while the job runs:"
            grep '^under-tmpdir ' "$MSD/main.log" | sort -u | head -8 | sed "s#$MSD/tmpdir#<TMPDIR>#; s/^/      /"
            FAIL=1
        fi
    fi
    # The control: neither variable, and a TMPDIR of its own under the base.
    if ! _ctl=$(mktemp -d "$_base/hpcopt_1ms.XXXXXX" 2>/dev/null); then
        _ctl=""
        echo "FAIL: cannot create a directory under $_base for the control launch"; FAIL=1
    else
        env -u OMPI_MCA_orte_tmpdir_base -u OMPI_MCA_orte_local_tmpdir_base TMPDIR="$_ctl" timeout 60 \
            mpirun -np 2 --oversubscribe sh -c "$MS_PROBE" < /dev/null > "$MSD/control.log" 2>&1
        rc=$?
        read -r n k <<< "$(ms_count "$MSD/control.log" loc "$_ctl/ompi.")"
        if [ "$rc" -eq 0 ] && [ "$n" -eq 2 ] && [ "$k" -eq 2 ]; then
            echo "ok  : control: without the variable the session directory follows TMPDIR ($k of $n ranks)"
        else
            echo "FAIL: control: without the variable, rc=$rc and $k of $n ranks have their session directory"
            echo "      under the control's TMPDIR; Open MPI does not place it the way this block assumes:"
            head -5 "$MSD/control.log" | cut -c1-200 | sed 's/^/      /'; FAIL=1
        fi
    fi
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1bt. saCeSS AND COSHADE: <maxevaluation> IS THE RUN'S TOTAL  (the"
echo "     evaluation-count exchange and the bound inside an iteration of"
echo "     ls_budget.c, on 2, 3, 4 and 8 real ranks)"
echo "==================================================================="
# For saCeSS and COSHADE (versions 3 and 8) every worker stops on evaluations
# when its view of the run's total -- its own count plus the last count every
# other rank sent it -- reaches <maxevaluation>. Their stop used to be
# `own count * evaluating ranks`, which ignores what the other workers did: on
# BBOB f15 (E 3000, np 2-4, master f5f2961) saCeSS ended at 0.45-1.00 of the
# budget, always below it, and COSHADE at 0.69-1.46 (7 and 6 runs of block
# 1me's input up to <iterprint>). And from the end of the initial population
# (budget_count_open) a gate refuses every evaluation of a worker whose view
# has reached it, so that no worker finishes an iteration past the budget.
# Every other method keeps that stop, and for
# them the exchange must do nothing at all. test_budget_total.c links the
# shipped ls_budget.c with -DMPI2 and drives it as the methods do, with uneven
# ranks, long local searches, a stop message, execute_Solver's drain and
# several solves in a row: it checks every call of the exchange against the
# send and crossing rules from the outside, drives the gate evaluation by
# evaluation (the in-path mode: the run's total against E, the crossers that
# trip, local searches' windows, a time-bound run, LSBUDGET_GLOBAL=0), and
# holds the exchange off for CeSS, aCeSS_dist, eSSm, hyper and saCDE; see
# its header for what it holds. It needs mpicc and mpirun, not the CORE binary;
# block 1me runs the binary itself. A launch whose rank dies inside MPI_Init
# (Open MPI's PMIx start-up, see block 1me) is made once more, and said.
( FAIL=0; load_binary_env || exit 1
BTD=$(mktemp -d)
GATE_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized"
# ls_budget.c's run-time guard asks evaluating_processes (structure_paralleltestbed.c):
# the shipped one and getnumversion beside it, extracted VERBATIM as block 1b does.
: > "$BTD"/eval_ranks.inc
for sig in "int getnumversion(experiment_total *exptotal){" \
           "int evaluating_processes(experiment_total *exp) {"; do
    awk -v s="$sig" '
        index($0, s) == 1 { p = 1 }
        p                 { print }
        p && $0 == "}"    { p = 0 }
    ' ../src/method_module/structure_paralleltestbed.c >> "$BTD"/eval_ranks.inc
    echo "" >> "$BTD"/eval_ranks.inc
done
{ echo '#include <stdio.h>'; echo '#include <string.h>'
  echo '#include <structure_paralleltestbed.h>'
  cat "$BTD"/eval_ranks.inc; } > "$BTD"/eval_ranks.c
if [ "$(grep -c '^}' "$BTD"/eval_ranks.inc)" -ne 2 ]; then
    echo "FAIL: getnumversion/evaluating_processes not found in structure_paralleltestbed.c"; FAIL=1
elif ! command -v mpicc >/dev/null 2>&1 || ! command -v mpirun >/dev/null 2>&1; then
    echo "FAIL: mpicc or mpirun is not on PATH in the binary environment"; FAIL=1
elif mpicc -DMPI2 -O0 -o "$BTD"/test_budget_total test_budget_total.c \
        ../src/method_module/ls_budget.c "$BTD"/eval_ranks.c $GATE_INC -lm > "$BTD"/build.log 2>&1; then
    for np in 2 3 4 8; do
        for try in 1 2; do
            # < /dev/null: mpirun forwards stdin to rank 0.
            timeout 120 mpirun -np $np --oversubscribe "$BTD"/test_budget_total \
                < /dev/null > "$BTD"/np$np.log 2>&1
            rc=$?
            # A rank that dies inside MPI_Init never ran the test (Open MPI's
            # PMIx client on a loaded login node, "OPAL ERROR: Unreachable in
            # file pmix3x_client.c"): launched once more, and said. Any other
            # failure, or a second one, is a FAIL below.
            if [ "$rc" -ne 0 ] && [ "$try" = 1 ] && \
               grep -a -q 'before MPI_INIT completed\|An error occurred in MPI_Init' "$BTD"/np$np.log; then
                echo "note: test_budget_total at np $np died in MPI_Init (rc=$rc); launched once more. First lines:"
                grep -a -h -m 2 'OPAL ERROR\|before MPI_INIT completed' "$BTD"/np$np.log | cut -c1-160 | sed 's/^/      /'
                continue
            fi
            break
        done
        grep -E '^(ok  |FAIL|info):' "$BTD"/np$np.log
        if [ "$rc" -ne 0 ] || ! grep -q "^test_budget_total (np $np): PASSED" "$BTD"/np$np.log; then
            echo "FAIL: test_budget_total at np $np came back rc=$rc"
            grep -v -E '^(ok  |FAIL|info):' "$BTD"/np$np.log | tail -10 | sed 's/^/      /'
            FAIL=1
        else
            echo "ok  : test_budget_total at np $np: PASSED"
        fi
    done
else
    echo "FAIL: test_budget_total.c did not build with mpicc -DMPI2"
    tail -10 "$BTD"/build.log | sed 's/^/      /'; FAIL=1
fi
rm -rf "$BTD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1na. NATURAL COORDINATES  (the sampling space of the generators,"
echo "     the box checker, natural points everywhere)"
echo "==================================================================="
# <log_scale> is used ONLY to draw new points (internal note 2026-10-16-natural-coordinates-design): every point that
# exists is in the problem's natural coordinates. Where a point may be drawn is
# decided in one place, src/method_module/sampling_space.c, and this block holds
# it to the table of variable kinds -- every row, the real boxes of the shipped inputs,
# and the fallback with its one warning. No CORE binary: the shipped sources are
# compiled here, as in block 1b.
( FAIL=0; load_gate_env || exit 1
NAD=$(mktemp -d)
NA_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../lib/gsl-1.14/include"
if gcc -O0 -o "$NAD/test_sampling_space" test_sampling_space.c \
       ../src/method_module/sampling_space.c $NA_INC -lm 2> "$NAD/tss.log"; then
    "$NAD/test_sampling_space" || FAIL=1
else
    echo "FAIL: test_sampling_space.c did not build"; head -20 "$NAD/tss.log" | sed 's/^/      /'; FAIL=1
fi
# <log_search> (internal note 2026-10-20-log-search-design): the two maps of the sampling
# space -- G after the generators, E before the objective and the outputs, N for a
# natural point that enters the method, dx/dy and the chain rule of calcj_ -- per
# kind of variable in both variants, the refusals ERROR[66]/[67], the checker, and
# the two objective entries. The method's box and the input's points come from three
# functions of structure_paralleltestbed.c, extracted VERBATIM as block 1b extracts
# its two: linking the whole file would drag in the GSL and the input layer.
: > "$NAD/charge.inc"
for sig in "int chargeboundsnconst_(void *exp_," "int chargebounds_(void *exp_," \
           "void loadinitpoints_( void *exp_,"; do
    awk -v s="$sig" '
        index($0, s) == 1 { p = 1 }
        p                 { print }
        p && $0 == "}"    { p = 0 }
    ' ../src/method_module/structure_paralleltestbed.c >> "$NAD/charge.inc"
done
if [ "$(grep -c '^}' "$NAD/charge.inc")" -ne 3 ]; then
    echo "FAIL: chargeboundsnconst_/chargebounds_/loadinitpoints_ not all found in structure_paralleltestbed.c"; FAIL=1
elif gcc -O0 -DHPCOPT_TEST_CHARGE -I"$NAD" -o "$NAD/test_log_search" test_log_search.c \
       ../src/method_module/sampling_space.c ../src/method_module/evaluationinterface.c \
       ../src/method_module/ls_budget.c ../src/output/anytime.c $NA_INC -lm 2> "$NAD/tls.log"; then
    timeout 120 "$NAD/test_log_search" || FAIL=1
else
    echo "FAIL: test_log_search.c did not build"; head -20 "$NAD/tls.log" | sed 's/^/      /'; FAIL=1
fi
# THE STAGE-2 FILTER'S NORMALISATION (transform_norm, localsolver.f90), VERBATIM:
# a point on a nonzero lower bound keeps its distance to the others.
awk '(!p) && /^[ \t]*SUBROUTINE transform_norm[ \t]*[(]/ { p = 1 }
     p { print }
     p && /^[ \t]*END SUBROUTINE transform_norm[ \t]*$/ { p = 0 }' \
    ../src/method_module_fortran/eSS/localsolvers/localsolver.f90 > "$NAD/transform_norm.inc"
if [ "$(grep -c 'END SUBROUTINE' "$NAD/transform_norm.inc")" -ne 1 ]; then
    echo "FAIL: transform_norm not found in localsolver.f90"; FAIL=1
elif gfortran -cpp -ffree-line-length-none -I"$NAD" -J "$NAD" -o "$NAD/test_transform_norm" \
        ../src/method_module_fortran/eSS/scattersearchtypes.f90 test_transform_norm.f90 > "$NAD/ttn.log" 2>&1; then
    "$NAD/test_transform_norm" || FAIL=1
else
    echo "FAIL: test_transform_norm.f90 did not build"; tail -10 "$NAD/ttn.log" | sed 's/^/      /'; FAIL=1
fi
# HPCOPT_CHECK_BOX: off it is inert, on it ends the run at the first point outside
# [lb, ub] -- tested AFTER the evaluation's own bound correction, on the point
# actually evaluated.
if gcc -O0 -o "$NAD/test_box_check" test_box_check.c ../src/method_module/evaluationinterface.c \
       ../src/method_module/ls_budget.c ../src/method_module/sampling_space.c ../src/output/anytime.c \
       $NA_INC -lm 2> "$NAD/tbc.log"; then
    "$NAD/test_box_check" || FAIL=1
else
    echo "FAIL: test_box_check.c did not build"; head -20 "$NAD/tbc.log" | sed 's/^/      /'; FAIL=1
fi
# EVERY OBJECTIVE CALL IS CHECKED. Source assertions, because the defects this
# switch exists for were a coordinate change someone forgot at ONE call site:
# every objective call in the two C files must come after a hpcopt_check_box in
# the same function (a function ends with a `}` in column 0), and the counts are
# pinned so that a new call site cannot slip in unchecked.
for spec in "../src/method_module/evaluationinterface.c:2" "../src/method_module/localsolvers.c:13"; do
    f=${spec%%:*}; want=${spec##*:}
    got=$(awk '
        /^\}/                                          { armed = 0 }
        /hpcopt_check_box\(/ && !/^void / && !/^int /  { armed = 1 }
        /fitnessfunction\(|->func\(/                   { calls++; if (armed) ok++
                                                         else print "      UNCHECKED " FILENAME ":" FNR > "/dev/stderr" }
        END { print (calls + 0) "/" (ok + 0) }' "$f")
    if [ "$got" = "$want/$want" ]; then
        echo "ok  : $(basename "$f"): $want objective call(s), each after hpcopt_check_box"
    else
        echo "FAIL: $(basename "$f"): objective calls/checked = $got, expected $want/$want"; FAIL=1
    fi
done
if awk '/^[ \t]*SUBROUTINE call_local_solver/ { p = 1 }
        p && /CALL hpcopt_check_box_ls\(/ && !d { c = 1 }
        p && /nl2sol\.dn2gb/                     { d = 1 }
        /^[ \t]*END SUBROUTINE call_local_solver/ { p = 0 }
        END { exit !c }' ../src/method_module_fortran/eSS/localsolvers/localsolver.f90; then
    echo "ok  : call_local_solver checks the start point before it dispatches"
else
    echo "FAIL: call_local_solver does not CALL hpcopt_check_box_ls before its first branch"; FAIL=1
fi
# THE OBJECTIVE SEES THE SEARCH'S POINT, AND THE GENERATORS HAND BACK NATURAL ONES.
if gcc -O0 -o "$NAD/test_natural_eval" test_natural_eval.c ../src/method_module/evaluationinterface.c \
       ../src/method_module/ls_budget.c ../src/method_module/sampling_space.c ../src/output/anytime.c \
       $NA_INC -lm 2> "$NAD/tne.log"; then
    "$NAD/test_natural_eval" || FAIL=1
else
    echo "FAIL: test_natural_eval.c did not build"; head -20 "$NAD/tne.log" | sed 's/^/      /'; FAIL=1
fi
ESS=../src/method_module_fortran/eSS
cp $ESS/scattersearchtypes.f90 $ESS/common_functions.f90 test_generator_natural.f90 "$NAD"/
awk -v s=create_init_solutions '
    (!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*[(]") { p = 1 }
    p { print }
    p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$") { p = 0 }' $ESS/scattersearchfunctions.f90 \
    > "$NAD/create_init_solutions.inc"
if [ "$(grep -c 'END SUBROUTINE create_init_solutions' "$NAD/create_init_solutions.inc")" -ne 1 ]; then
    echo "FAIL: create_init_solutions not found in scattersearchfunctions.f90"; FAIL=1
elif gcc -O0 -c test_generator_natural_main.c -o "$NAD/tgm.o" $NA_INC 2> "$NAD/tgn.log" && \
     gcc -O0 -c ../src/method_module/sampling_space.c -o "$NAD/ss.o" $NA_INC 2>> "$NAD/tgn.log" && \
     gcc -O0 -c test_donor_stubs.c -o "$NAD/tds.o" 2>> "$NAD/tgn.log" && \
     ( cd "$NAD" && gfortran -fcheck=bounds -std=legacy -cpp -o tgen scattersearchtypes.f90 \
          common_functions.f90 test_generator_natural.f90 tgm.o ss.o tds.o -lm ) >> "$NAD/tgn.log" 2>&1; then
    "$NAD/tgen" || FAIL=1
else
    echo "FAIL: test_generator_natural did not build"; tail -20 "$NAD/tgn.log" | sed 's/^/      /'; FAIL=1
fi
# NO COORDINATE CHANGE OUTSIDE THE GENERATORS. Source assertions in the shape of
# block 1cs: for years the defects of <log_scale> were a translate/detranslate
# pair someone forgot; with no pair left there is nothing to forget, and these
# patterns are the shapes the translation was made of. Every file is scanned,
# comments included: a comment that still names bench.translation describes a
# field that no longer exists (src/dump_config.c's header did, until the
# integration of the programme corrected it).
if grep -rnE --include='*.c' --include='*.h' --include='*.f90' \
       '(^|[^a-z_])(de)?translation[ ]*\(|transconst|bench\.translation|logandtranslation_|convtrans|detranslationinterface' \
       ../src ../include ../benchmarks/nist > "$NAD/coords.txt"; then
    echo "FAIL: translation code is back:"; sed 's/^/      /' "$NAD/coords.txt"; FAIL=1
else
    echo "ok  : no translate/detranslate code in src/, include/ or benchmarks/nist"
fi
if grep -rnE '^[^!]*CALL[ \t]+convertto(log|normal)' $ESS > "$NAD/conv.txt"; then
    echo "FAIL: a Fortran caller of converttolog*/converttonormal* is left:"; sed 's/^/      /' "$NAD/conv.txt"; FAIL=1
else
    echo "ok  : no Fortran code converts a point to or from the log box"
fi
# EVERY GENERATOR CALL IS FOLLOWED BY G: random_Vector_5/_SEED and the two
# random_det_* draws into xl_log/xu_log, and coshade's initpopulationgenerate.
# G is hpcopt_sampling_to_method: the map to the natural point in the natural
# variant, the identity with <log_search> 1.
if awk '
    /^[ \t]*!/ { next }
    /CALL[ \t]+(random_Vector_5|random_Vector_SEED|random_det_Vector_5|random_det_Vector_SEED)[ \t]*\(.*xl_log/ ||
    /CALL[ \t]+initpopulationgenerate[ \t]*\(/ {
        sites++; pf = FILENAME; pend = FNR + (($0 ~ /initpopulationgenerate/) ? 30 : 4); next }
    pend && FILENAME == pf && FNR <= pend && /CALL[ \t]+hpcopt_sampling_to_method[ \t]*\(/ { mapped++; pend = 0 }
    END { printf "%d %d\n", sites, mapped > "/dev/stderr"; exit !(sites == 13 && mapped == 13) }
    ' $ESS/*.f90 2> "$NAD/gen.txt"; then
    echo "ok  : 13 generator calls, each followed by G (hpcopt_sampling_to_method)"
else
    echo "FAIL: generator calls / followed by G = $(cat "$NAD/gen.txt"), expected 13 13"; FAIL=1
fi
# AND G HAS NO OTHER CALLER. A point the method holds is in its coordinates
# already; mapped again it would move. Every call site in src/ and benchmarks/,
# Fortran and C, counted: 13, so with the guard above each one is G of a draw.
# The untracked parPE/AMICI/Ipopt tree (benchmarks/.../lib_cell_cycle_petab/parPE,
# about 575 MB, never ours) is pruned: reading it is what made these greps slow
# enough to time the block out under ctest. Only that untracked directory: the
# tracked .../source/benchmarks/systemsBiology/parPE model directory is read.
# grep -H always names the file, however xargs splits the list.
na_files() {
    find "$@" -path ../benchmarks/systemsBiology/lib_cell_cycle_petab/parPE -prune -o -type f -print0
}
NMAP=$( { na_files ../src ../benchmarks |
              xargs -0 grep -HnIiE --include='*.f90' --include='*.F90' --include='*.inc' \
              '^[^!]*CALL[ \t]+hpcopt_sampling_to_method[ \t]*\('
          na_files ../src ../benchmarks |
              xargs -0 grep -HnIE --include='*.c' --include='*.cpp' --include='*.h' \
              'hpcopt_sampling_to_method_[ \t]*\(' |
              grep -vE '^[^:]*:[0-9]+:[ \t]*void[ \t]+hpcopt_sampling_to_method_'; } | wc -l)
if [ "$NMAP" -eq 13 ]; then
    echo "ok  : G has 13 call sites, one after each generator call"
else
    echo "FAIL: G (hpcopt_sampling_to_method) has $NMAP call sites, expected the 13 after the generator calls"; FAIL=1
fi
# THE TWO-MAP RULE. A point crosses
# between the method's coordinates and the natural ones at a fixed set of places,
# each with its one map: G after the 13 draws above; E where a method point
# reaches the objective or the output; N where a natural point enters the method.
# The old generator map, which always went to natural, is gone by name (the
# same pruned file list as above). xargs runs grep several times and exits 123
# when any one run finds nothing, so the verdict is the output, not the status.
na_files ../src ../include ../benchmarks |
    xargs -0 grep -HnIE 'hpcopt_sampling_to_natural' > "$NAD/oldmap.txt" || true
if [ -s "$NAD/oldmap.txt" ]; then
    echo "FAIL: the old generator map hpcopt_sampling_to_natural is still named:"; sed 's/^/      /' "$NAD/oldmap.txt"; FAIL=1
else
    echo "ok  : hpcopt_sampling_to_natural is gone: G is the generators' one map"
fi
# E before the objective, function by function: each C function of the two files
# that calls the objective, and whether it asks hpcopt_eval_point first. Those that
# do are the ones a log-variant point reaches: the global entry, dhc's and
# misqp's entry, nl2sol's four calls, cmaes, fides' callback, fidesc's two
# evaluations, and the gradient and the derivative-free NLopt callbacks -- since
# 2026-10-22 every one of them,
# so none is left without E (those would be the wrappers of solvers the log
# variant refuses with ERROR[67]). C sort order.
for spec in "../src/method_module/evaluationinterface.c|callfitnessfunctionfortranopenmp2_ callfitnessfunctionfortranopenmp_|" \
            "../src/method_module/localsolvers.c|NL2SOL_pe calcj_ calcr_ callcmaes_ fides_eval_cb fidesc_eval_cost fidesc_eval_full fitnessfunction_nlopt fitnessfunction_nlopt_dfo ls_check_residual_convention|"; do
    f=${spec%%|*}; rest=${spec#*|}; want_e=${rest%%|*}; want_n=${rest#*|}
    got=$(awk '
        /^[A-Za-z].*\(/ && !/;[ \t]*$/ { fn = $0; sub(/\(.*/, "", fn); n = split(fn, w, /[ \t*]+/); fn = w[n]; ev = 0 }
        /hpcopt_eval_point\(/          { ev = 1 }
        /fitnessfunction\(|->func\(/   { if (ev) E[fn] = 1; else N[fn] = 1 }
        END { for (k in E) printf "E %s\n", k; for (k in N) printf "N %s\n", k }' "$f")
    ge=$(echo "$got" | awk '$1 == "E" { print $2 }' | LC_ALL=C sort | tr '\n' ' ' | sed 's/ $//')
    gn=$(echo "$got" | awk '$1 == "N" { print $2 }' | LC_ALL=C sort | tr '\n' ' ' | sed 's/ $//')
    if [ "$ge" = "$want_e" ] && [ "$gn" = "$want_n" ]; then
        echo "ok  : $(basename "$f"): E before the objective in [$ge]; without it, refused by the log variant: [${gn:-none}]"
    else
        echo "FAIL: $(basename "$f"): E before the objective in [$ge], expected [$want_e]; without it [$gn], expected [$want_n]"; FAIL=1
    fi
done
# ...and the solvers the log variant runs are exactly the ones whose wrappers
# apply E: dhc and misqp (callfitnessfunctionfortranopenmp2_), nl2sol (NL2SOL_pe,
# calcr_, calcj_), the three derivative-free NLopt searches
# (fitnessfunction_nlopt_dfo), the gradient NLopt solvers (fitnessfunction_nlopt),
# cmaes (callcmaes_), fides (fides_eval_cb) and fidesc (fidesc_eval_cost and
# fidesc_eval_full): every local solver an input may name (hpcopt_local_solvers,
# input_fields.h). The refusal reads this list. The array may span lines.
LSS=$(awk '/log_search_solvers\[\] = \{/,/\};/' ../src/method_module/sampling_space.c | tr -s ' \n' ' ' | sed 's/ $//')
if [ "$LSS" = 'static const char *const log_search_solvers[] = { "dhc", "nl2sol.dn2gb", "nl2sol.dn2fb", "misqp", "nlopt.SBPLX", "nlopt.BOBYQA", "nlopt.PRAXIS", "nlopt.LBFGS", "nlopt.VAR1", "cmaes", "fides", "fides.gn", "fidesc", "fidesc.gn", NULL };' ]; then
    echo "ok  : the log variant's local solvers are dhc, nl2sol.dn2gb, nl2sol.dn2fb, misqp, nlopt.SBPLX/BOBYQA/PRAXIS/LBFGS/VAR1, cmaes, fides, fides.gn, fidesc and fidesc.gn, the wrappers that apply E"
else
    echo "FAIL: log_search_solvers in sampling_space.c is not { dhc, nl2sol.dn2gb, nl2sol.dn2fb, misqp, nlopt.SBPLX, nlopt.BOBYQA, nlopt.PRAXIS, nlopt.LBFGS, nlopt.VAR1, cmaes, fides, fides.gn, fidesc, fidesc.gn }: $LSS"; FAIL=1
fi
# THE CHAIN RULE IN fides' CALLBACK: the gradient fides steps with is d f / d y
# (fides_gradient_to_method on the gradient it copied), and the Gauss-Newton
# Hessian is built from J_y, the Jacobian turned before dsyrk reads it -- in
# ls_gn_hessian_assemble, which the callback hands that gradient.
if awk '/^static int ls_gn_hessian_assemble\(/ { p = 1 }
        p && /hpcopt_sampling_jacobian_to_method\(exp->test\.bench\.sampling, x, res->J, m\)/ { jy = 1 }
        p && jy && /dsyrk_\(/ { ok = 1 }
        p && /^\}/ { p = 0 }
        END { exit !ok }' ../src/method_module/localsolvers.c; then
    echo "ok  : ls_gn_hessian_assemble turns J into J_y before the Gauss-Newton product"
else
    echo "FAIL: ls_gn_hessian_assemble does not apply the chain rule to J before dsyrk"; FAIL=1
fi
for pair in fides_eval_cb:fides fidesc_eval_full:fidesc; do
    f=${pair%%:*}; w=${pair##*:}
    if awk -v f="$f" -v w="$w" '
            $0 ~ ("^static (void|int) " f "\\(") { p = 1 }
            p && /memcpy\(g, res->g, n \* sizeof\(double\)\)/ { c = 1 }
            p && c && /fides_gradient_to_method\(exp->test\.bench\.sampling, x, g, n\)/ { gy = 1 }
            p && gy && index($0, "ls_gn_hessian_assemble(exp, \"" w ".gn\", x, res, n, value, g, H)") { ok = 1 }
            p && /^\}/ { p = 0 }
            END { exit !ok }' ../src/method_module/localsolvers.c; then
        echo "ok  : $f applies the chain rule to the gradient it copied, then builds the Gauss-Newton Hessian from it"
    else
        echo "FAIL: $f does not apply the chain rule to its gradient before ls_gn_hessian_assemble"; FAIL=1
    fi
done
# THE CHAIN RULE. calcj_ hands NL2SOL d r / d y: the benchmark's Jacobian with
# respect to x, column j times dx_j/dy_j, AFTER it is copied out of the result.
if awk '/^int calcj_\(/ { p = 1 }
        p && /dr__\[k\] = res->J\[k\]/ { c = 1 }
        p && c && /hpcopt_sampling_jacobian_to_method\(exp->test\.bench\.sampling, x, dr__, \*n\)/ { ok = 1 }
        p && /^\}/ { p = 0 }
        END { exit !ok }' ../src/method_module/localsolvers.c; then
    echo "ok  : calcj_ applies the chain rule to the Jacobian it copied (hpcopt_sampling_jacobian_to_method)"
else
    echo "FAIL: calcj_ does not apply the chain rule to the Jacobian after copying it"; FAIL=1
fi
# E AT THE OUTPUT. savehdf5point_ (results.h5/json: the curve and /worker_N/best/x)
# and updateresultsess_ (/global/x, XSOLUTION, BEST SOLUTION) map the method's
# point before anything reads it, and nothing else in src/ calls the output map.
NOUT=$(grep -rnIE 'hpcopt_sampling_output_point[ \t]*\(' ../src | wc -l)
if [ "$NOUT" -eq 2 ] && \
   awk '/^void savehdf5point_\(/ { p = 1 }
        p && /jsonout_record_point\(|g_best_x\[i\] = x\[i\]/ && !m { bad = 1 }
        p && /x = hpcopt_sampling_output_point\(/ { m = 1 }
        p && /^\}/ { p = 0 }
        END { exit !(m && !bad) }' ../src/output/output_hdf5.c && \
   awk '/^void updateresultsess_\(/ { p = 1 }
        p && /print_end_file_\(|MPI_Gather\(xbest|bestx_value\[i\] = xbest/ && !m { bad = 1 }
        p && /xbest = hpcopt_sampling_output_point\(/ { m = 1 }
        p && /^\}/ { p = 0 }
        END { exit !(m && !bad) }' ../src/output/output.c; then
    echo "ok  : E at the output: savehdf5point_ and updateresultsess_ map the method's point first; no other caller"
else
    echo "FAIL: the output map is not the first use of x in savehdf5point_/updateresultsess_, or has other callers ($NOUT)"; FAIL=1
fi
# N: the input's <point>s, the one natural point that enters a method -- and the
# official NIST start point a --localsolve-nist search starts from (block 6f).
NN=$(grep -rnIE 'hpcopt_sampling_natural_to_method[ \t]*\(' ../src | wc -l)
if [ "$NN" -eq 2 ] && awk '/^void loadinitpoints_\(/ { p = 1 }
                           p && /hpcopt_sampling_natural_to_method\(/ { n = 1 }
                           p && /^\}/ { p = 0 }
                           END { exit !n }' ../src/method_module/structure_paralleltestbed.c && \
   awk '/^int run_localsolve_nist\(/ { p = 1 }
        p && /hpcopt_sampling_natural_to_method\(/ { n = 1 }
        p && /^\}/ { p = 0 }
        END { exit !n }' ../src/localsolve_nist.c; then
    echo "ok  : N only in loadinitpoints_ and run_localsolve_nist: the input's points, and a NIST start point, enter the method through it"
else
    echo "FAIL: hpcopt_sampling_natural_to_method has $NN call site(s) in src/, expected two, in loadinitpoints_ and run_localsolve_nist"; FAIL=1
fi
# THE METHOD'S BOX: handed to the methods by chargebounds_/chargeboundsnconst_, to
# NL2SOL by NL2SOL_pe, to --localsolve-nist's solver, and checked against by
# evaluationinterface.c -- nowhere else.
NMB=$(grep -rnIE 'hpcopt_sampling_method_box[ \t]*\(' ../src | awk -F: '{ print $1 }' | LC_ALL=C sort | uniq -c |
      awk '{ printf "%s:%s ", $2, $1 }')
if [ "$NMB" = "../src/localsolve_nist.c:1 ../src/method_module/evaluationinterface.c:1 ../src/method_module/localsolvers.c:1 ../src/method_module/structure_paralleltestbed.c:2 " ]; then
    echo "ok  : the method box comes from chargebounds_/chargeboundsnconst_, NL2SOL_pe and run_localsolve_nist, and the checker"
else
    echo "FAIL: hpcopt_sampling_method_box call sites: $NMB"; FAIL=1
fi
# THE LOG-BOX BOUNDS REACH NOTHING BUT THE DRAWS: see check_logbox_bounds.awk.
LBF=$(find $ESS -name '*.f90' | sort)
if awk -f check_logbox_bounds.awk pass=1 $LBF pass=2 $LBF > "$NAD/lbox.txt" 2> "$NAD/lbox_n.txt"; then
    read -r LBS LBN LBB < "$NAD/lbox_n.txt"
    echo "ok  : xl_log/xu_log reach only hpcopt_sampling_box, the generators and routines that hand them on ($LBS statements, $LBN files)"
else
    echo "FAIL: xl_log/xu_log are used outside the draws ($(cat "$NAD/lbox_n.txt"): statements files bad):"
    sed 's/^/      /' "$NAD/lbox.txt"; FAIL=1
fi
# MISQP'S ITERATE IS EVALUATED INSIDE THE BOX. RUN_MISQP puts the iterate the
# library hands back on [XL, XU] before its function value (ifail = -1) and
# before its gradient (ifail = -2): MISQP moves a variable onto a bound as
# x + (xl - x), which can land a few ulps outside (B2, 27 of 116 variables 2 ulps
# below lb: HPCOPT_CHECK_BOX, 2026-10-18). The clamp itself is test_misqp_fd's.
if awk '/^SUBROUTINE RUN_MISQP/ { p = 1 }
        p && /if \(ifail \.EQ\. -1\) then/ { b = 1; next }
        p && /if \(ifail \.EQ\. -2\) then/ { b = 2; next }
        p && b && /CALL misqp_clamp_iterate\(/ { c[b] = 1 }
        p && b && (/callfitnessfunctionfortranopenmp2\(/ || /CALL evaluate_gradient/) { if (!c[b]) bad = 1; b = 0 }
        /^END SUBROUTINE RUN_MISQP/ { p = 0 }
        END { exit !(c[1] && c[2] && !bad) }' ../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90; then
    echo "ok  : RUN_MISQP puts MISQP's iterate on the box before it evaluates its value and its gradient"
else
    echo "FAIL: RUN_MISQP evaluates MISQP's iterate without putting it on the box first"; FAIL=1
fi
# dhc's denormalised point stays in the box (HPCOPT_CHECK_BOX found it outside by rounding).
awk '(!p) && /^[ \t]*SUBROUTINE dhc_denormalise[ \t]*[(]/ { p = 1 }
     p { print }
     p && /^[ \t]*END SUBROUTINE dhc_denormalise[ \t]*$/ { p = 0 }' \
    ../src/method_module_fortran/eSS/localsolvers/dhc/dhc.f90 > "$NAD/dhc_denormalise.inc"
cp $ESS/scattersearchtypes.f90 test_dhc_denormalise.f90 "$NAD"/
if [ "$(grep -c 'END SUBROUTINE dhc_denormalise' "$NAD/dhc_denormalise.inc")" -ne 1 ]; then
    echo "FAIL: dhc_denormalise not found in dhc.f90"; FAIL=1
elif ( cd "$NAD" && gfortran -fcheck=bounds -std=legacy -cpp -o tddn scattersearchtypes.f90 \
          test_dhc_denormalise.f90 ) > "$NAD/tddn.log" 2>&1; then
    "$NAD/tddn" || FAIL=1
else
    echo "FAIL: test_dhc_denormalise.f90 did not build"; tail -10 "$NAD/tddn.log" | sed 's/^/      /'; FAIL=1
fi
# eLSHADE+ AND COSHADE MUTATE IN NATURAL COORDINATES. The kernel routines are
# extracted VERBATIM, as block 1c extracts the archive routines; the same test is
# compiled against each kernel.
cp $ESS/scattersearchtypes.f90 $ESS/common_functions.f90 test_shade_natural.f90 "$NAD"/
gcc -O0 -c test_shade_natural_main.c -o "$NAD/tsm.o" $NA_INC 2> "$NAD/tsn.log" && \
gcc -O0 -c test_shade_natural_stubs.c -o "$NAD/tst.o" 2>> "$NAD/tsn.log" && \
for src in ../src/method_module/evaluationinterface.c ../src/method_module/ls_budget.c \
           ../src/method_module/sampling_space.c ../src/output/anytime.c; do
    gcc -O0 -c "$src" -o "$NAD/$(basename "$src" .c).o" $NA_INC 2>> "$NAD/tsn.log" || echo "FAIL: $src did not compile"
done
for KERNEL in shade coshade; do
    KDEF=; [ "$KERNEL" = coshade ] && KDEF=-DKERNEL_COSHADE
    : > "$NAD/kernel_combine.inc"
    for r in create_adapt_vars calc_CR_F combine_shade; do
        awk -v s="$r" '(!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*[(]") { p = 1 }
                       p { print }
                       p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$") { p = 0 }' "$ESS/$KERNEL.f90" >> "$NAD/kernel_combine.inc"
        echo "" >> "$NAD/kernel_combine.inc"
    done
    if [ "$(grep -c 'END SUBROUTINE' "$NAD/kernel_combine.inc")" -ne 3 ]; then
        echo "FAIL: create_adapt_vars/calc_CR_F/combine_shade not all in $KERNEL.f90"; FAIL=1; continue
    fi
    if ( cd "$NAD" && gfortran -fcheck=bounds -std=legacy -cpp $KDEF -o "tshn_$KERNEL" scattersearchtypes.f90 \
            common_functions.f90 test_shade_natural.f90 tsm.o tst.o evaluationinterface.o ls_budget.o \
            sampling_space.o anytime.o -lm ) >> "$NAD/tsn.log" 2>&1; then
        timeout 120 "$NAD/tshn_$KERNEL" "$KERNEL" || FAIL=1
    else
        echo "FAIL: test_shade_natural did not build against $KERNEL.f90"; tail -15 "$NAD/tsn.log" | sed 's/^/      /'; FAIL=1
    fi
done
# -I: the in-tree Makefile build leaves its objects in src/, and a stale one
# still holding the symbol is not source (independent review, 2026-10-19).
if grep -rnI 'hpcopt_sampling_to_search' ../src ../include > "$NAD/interim.txt"; then
    echo "FAIL: the interim log-box map is still there:"; sed 's/^/      /' "$NAD/interim.txt"; FAIL=1
else
    echo "ok  : nothing maps a point into the log box any more"
fi
# WHAT NOTHING CALLS ANY MORE IS GONE: the log-box converters (the last caller,
# print_end_file_'s methodDE branch, goes with them), their 1e-6 constant, the
# dead benchmark initialisers, the dead evaluation entry, and the Fortran
# log_var plumbing the sampling space replaced, and log_vector, which logged a
# vector in place and had no caller left. Code shapes, not words: a comment
# may still say what used to be there. -I as above.
: > "$NAD/dead.txt"
grep -rnIE 'convertto(log|normal)[0-9]*_?[ \t]*\(' ../src ../include >> "$NAD/dead.txt"
grep -rnIE '#[ \t]*define[ \t]+EPSILON_LOG|[(=,][ \t]*EPSILON_LOG|EPSILON_LOG[ \t]*[),;]' ../src ../include >> "$NAD/dead.txt"
grep -rnIE 'initializebenchmarks(openmp)?_[ \t]*\(' ../src ../include >> "$NAD/dead.txt"
grep -rnIE 'callfitnessfunctionfortran_[ \t]*\(' ../src ../include >> "$NAD/dead.txt"
grep -rnIE '^[^!]*log_var' $ESS >> "$NAD/dead.txt"
grep -rnIiE '^[^!]*log_vector[ \t]*\(' $ESS >> "$NAD/dead.txt"
if [ -s "$NAD/dead.txt" ]; then
    echo "FAIL: dead coordinate code is left:"; sed 's/^/      /' "$NAD/dead.txt"; FAIL=1
else
    echo "ok  : no log-box converter or its constant, no dead initialiser or entry, no log_var or log_vector"
fi
# HPCOPT_CHECK_BOX IS READ AT SETUP, before any OpenMP region (it used to be read
# lazily on the first evaluation, which can be inside one).
if grep -qE '^[[:space:]]*hpcopt_box_check_refresh\(\);' ../src/setup_benchmarks_HPC.c; then
    echo "ok  : HPCOPT_CHECK_BOX is read once at setup (setup_benchmark_hpc)"
else
    echo "FAIL: setup_benchmark_hpc does not read HPCOPT_CHECK_BOX (hpcopt_box_check_refresh)"; FAIL=1
fi
# COSHADE HANDS ITS GENERATOR THE PROBES' DRAWS. initpopulationgenerate works in
# the sampling box and its opposition block mirrors the given columns, so they go
# in as the draws (all_y) and their natural points (all_x) only after the call
# (independent review, 2026-10-19; test_init_population.c, case_log_scaled).
if awk '/X0mat\(:, *np0 *- *n_given *\+ *1:np0\) *= *all_y\(/ && !y { y = NR }
        /CALL initpopulationgenerate\(/ && !c { c = NR }
        /X0mat\(:, *np0 *- *n_given *\+ *1:np0\) *= *all_x\(/ { x = NR }
        END { exit !(y && c && x && y < c && c < x) }' $ESS/coshade.f90; then
    echo "ok  : COSHADE hands its generator the probes' draws, and their natural points back after the call"
else
    echo "FAIL: COSHADE's given columns are not the probes' draws around initpopulationgenerate"; FAIL=1
fi
# misqp IN THE LOG VARIANT DIFFERENTIATES IN y. RUN_MISQP hands MISQP the method's
# point and box and evaluates through callfitnessfunctionfortranopenmp2_, which
# applies E, so its finite-difference gradient is that of y -> f(E(y)), with no
# chain rule of its own: evaluate_gradient and misqp_fd_direction, VERBATIM, against
# the shipped entry, guard and sampling space (test_misqp_log.f90, _main.c).
MQI=../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90
awk '/^SUBROUTINE evaluate_gradient /,/^END SUBROUTINE evaluate_gradient/' $MQI > "$NAD/evaluate_gradient.inc"
awk '/^INTEGER FUNCTION misqp_fd_direction/,/^END FUNCTION misqp_fd_direction/' $MQI > "$NAD/misqp_fd_direction.inc"
cp $ESS/scattersearchtypes.f90 $ESS/common_functions.f90 test_misqp_log.f90 "$NAD"/
if [ "$(grep -c '^END SUBROUTINE evaluate_gradient' "$NAD/evaluate_gradient.inc")" -ne 1 ] || \
   [ "$(grep -c '^END FUNCTION misqp_fd_direction' "$NAD/misqp_fd_direction.inc")" -ne 1 ]; then
    echo "FAIL: evaluate_gradient / misqp_fd_direction not found in misqp_interface.f90"; FAIL=1
elif gcc -O0 -c test_misqp_log_main.c -o "$NAD/tmlm.o" $NA_INC 2> "$NAD/tml.log" && \
     gcc -O0 -c ../src/method_module/evaluationinterface.c -o "$NAD/mlei.o" $NA_INC 2>> "$NAD/tml.log" && \
     gcc -O0 -c ../src/method_module/ls_budget.c -o "$NAD/mllb.o" $NA_INC 2>> "$NAD/tml.log" && \
     gcc -O0 -c ../src/method_module/sampling_space.c -o "$NAD/mlss.o" $NA_INC 2>> "$NAD/tml.log" && \
     gcc -O0 -c ../src/output/anytime.c -o "$NAD/mlat.o" $NA_INC 2>> "$NAD/tml.log" && \
     ( cd "$NAD" && gfortran -std=legacy -cpp -o tmlog scattersearchtypes.f90 common_functions.f90 \
          test_misqp_log.f90 tmlm.o mlei.o mllb.o mlss.o mlat.o -lm -lpthread ) >> "$NAD/tml.log" 2>&1; then
    "$NAD/tmlog" || FAIL=1
else
    echo "FAIL: test_misqp_log did not build"; tail -20 "$NAD/tml.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$NAD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1at. ANYTIME RECORD  (every new best at the moment it is evaluated,"
echo "     on the method's clock; the hooks at every evaluation site)"
echo "==================================================================="
# The record (src/output/anytime.c, internal note 2026-10-20-anytime-trace-design) is
# made from the evaluation hooks, so that the value a run had found BY its
# <maxtime> can be read even when one iteration outlasts the budget (AMIGO B1).
# test_anytime.c drives the recorder through a scripted sequence of evaluations
# with an injected clock -- improvements, ties, worse values, NaN, the
# infinities, +-DBL_MAX, derivative modes, count-only evaluations, the two
# origins, the text file byte for byte, constrained problems, threads -- and
# goes through the two evaluation entry points as shipped, where a point the
# run-time guard refuses must be neither counted nor recorded. Then the hook
# sites are pinned the way block 1na pins the box-check sites: per function,
# the objective calls and the record's calls, so a new objective call without a
# hook, or a hook gone, fails here; and the clock registration of the two
# sequential methods must be the statement right after their
# SYSTEM_CLOCK(count=clock_start). No CORE binary: the runs are blocks 1om and
# 1w (the file, the group, the key) and the integration checks of the record,
# which validation/check_anytime.py judges; test_check_anytime.py holds that
# checker to run directories made up by hand, each right or wrong in one way.
( FAIL=0; load_gate_env || exit 1
ATD=$(mktemp -d)
AT_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../lib/gsl-1.14/include"
if gcc -O0 -Wall -o "$ATD/test_anytime" test_anytime.c ../src/output/anytime.c \
       ../src/method_module/evaluationinterface.c ../src/method_module/ls_budget.c \
       ../src/method_module/sampling_space.c $AT_INC -lm -lpthread 2> "$ATD/build.log"; then
    "$ATD/test_anytime" "$ATD/scratch" || FAIL=1
else
    echo "FAIL: test_anytime.c did not build"; head -20 "$ATD/build.log" | sed 's/^/      /'; FAIL=1
fi
python3 test_check_anytime.py || FAIL=1
# THE HOOK SITES: "<function> <objective calls> <record calls>", per file. The
# residual-convention check is the one objective call with no hook, on purpose:
# the method never counts it. fides_eval_cb has one, its evaluation: a callback
# the guard refused is not counted by the method (callfides_ adds the search's
# evaluations, not fides' callbacks) and so not by the record either.
# callcmaes_ has three: the start, each sample, and the start alone when no
# coordinate is free (6ca5027); fitnessfunction_nlopt_dfo is the objective of
# nlopt.SBPLX/BOBYQA/PRAXIS (1148f6b). fidesc_eval_cost and fidesc_eval_full
# have one each, their evaluation (site 10; a refused call is not counted).
at_sites() {
    awk '/^[A-Za-z]/ && /\(/ && !/;[ \t]*$/ && !/^(typedef|struct|enum|union)/ {
             s = $0; sub(/\(.*/, "", s); n = split(s, w, /[ \t*]+/); fn = w[n] }
         /^\}/ { fn = "" }
         fn != "" && !/^[A-Za-z]/ && /fitnessfunction\(|->func\(/ { calls[fn]++ }
         fn != "" && /hpcopt_anytime_(eval|count)\(/ { hooks[fn]++ }
         END { for (f in calls) printf "%s %d %d\n", f, calls[f], hooks[f] + 0
               for (f in hooks) if (!(f in calls)) printf "%s 0 %d\n", f, hooks[f] }' "$1" | LC_ALL=C sort
}
AT_WANT_EI="callfitnessfunctionfortranopenmp2_ 1 1
callfitnessfunctionfortranopenmp_ 1 1"
AT_WANT_LS="NL2SOL_pe 1 1
calcj_ 1 1
calcr_ 1 1
callcmaes_ 3 3
fides_eval_cb 1 1
fidesc_eval_cost 1 1
fidesc_eval_full 1 1
fitnessfunction_nlopt 2 2
fitnessfunction_nlopt_dfo 1 1
ls_check_residual_convention 1 0"
for spec in "evaluationinterface.c:AT_WANT_EI" "localsolvers.c:AT_WANT_LS"; do
    f=../src/method_module/${spec%%:*}; var=${spec##*:}; want=${!var}
    got=$(at_sites "$f")
    if [ "$got" = "$want" ]; then
        echo "ok  : $(basename "$f"): every counted objective call is followed by the record ($(echo "$got" | wc -l) functions)"
    else
        echo "FAIL: $(basename "$f"): objective calls / record calls per function differ from the pinned table:"
        diff <(echo "$want") <(echo "$got") | sed 's/^/      /'; FAIL=1
    fi
done
for m in scattersearch shade; do
    if awk '/CALL SYSTEM_CLOCK\(count=clock_start\)/ { p = 1; next }
            p && /^[ \t]*!/ { next }
            p { ok = ($0 ~ /^[ \t]*CALL hpcopt_anytime_clock_start\(exp1\)[ \t]*$/); exit }
            END { exit !ok }' ../src/method_module_fortran/eSS/$m.f90; then
        echo "ok  : $m.f90 registers the record's origin right after SYSTEM_CLOCK(count=clock_start)"
    else
        echo "FAIL: $m.f90: the statement after SYSTEM_CLOCK(count=clock_start) is not CALL hpcopt_anytime_clock_start(exp1)"; FAIL=1
    fi
done
# THE METHODS' CLOCK. ScatterSearch and shade time themselves with gfortran's
# SYSTEM_CLOCK, and the record starts from the instant they read it. With
# default integers that count is CLOCK_MONOTONIC in milliseconds folded at 2^31
# -- it wraps every 24.86 days of the node's uptime, and a run that straddled
# the wrap timed itself backwards (cputime1 < 0: the <maxtime> stop, the
# convergence times, totaltime and shade's LPSR broken) -- and with 8-byte
# integers it is CLOCK_MONOTONIC in nanoseconds, the record's own clock.
# test_system_clock pins both readings on this gfortran; the declarations of the
# two methods must be the 8-byte ones.
if gfortran -c test_system_clock.f90 -o "$ATD/tsc.o" 2> "$ATD/tsc.log" && \
   gcc -O0 -o "$ATD/test_system_clock" test_system_clock_main.c "$ATD/tsc.o" -lgfortran 2>> "$ATD/tsc.log"; then
    "$ATD/test_system_clock" || FAIL=1
else
    echo "FAIL: test_system_clock did not build"; head -20 "$ATD/tsc.log" | sed 's/^/      /'; FAIL=1
fi
for m in scattersearch shade; do
    f=../src/method_module_fortran/eSS/$m.f90
    if grep -qE '^[[:space:]]*INTEGER\(KIND=8\) :: clock_rate, clock_start, clock_stop[[:space:]]*$' "$f" && \
       ! grep -qiE '^[[:space:]]*INTEGER[[:space:]]*::.*clock_(rate|start|stop)' "$f"; then
        echo "ok  : $m.f90 reads SYSTEM_CLOCK into 8-byte integers: nanoseconds, no 24.86-day wrap"
    else
        echo "FAIL: $m.f90: clock_rate, clock_start and clock_stop are not INTEGER(KIND=8)"; FAIL=1
    fi
done
nb=$(grep -c 'hpcopt_anytime_begin_run(exptotal, ' ../src/main_file.c)
ne=$(grep -c 'hpcopt_anytime_end_run();' ../src/main_file.c)
if [ "$nb" = 2 ] && [ "$ne" = 2 ]; then
    echo "ok  : main_file.c opens and closes the record in both run loops (single run and suite)"
else
    echo "FAIL: main_file.c has $nb begin_run and $ne end_run calls, expected 2 and 2"; FAIL=1
fi
# THE DROP KEEPS THE RECORD'S TEXT FILES unless every rank's record is whole in
# the merged files (a row the memory could not take, a write that failed): both
# run loops reduce hpcopt_anytime_complete over the ranks and hand it on.
nw=$(grep -c 'anytime_whole = anytime_record_whole();' ../src/main_file.c)
if [ "$nw" = 2 ] && grep -q 'output_drop_detail_files(rundir, nproc, !anytime_whole);' ../src/main_file.c; then
    echo "ok  : main_file.c keeps anytime_id<N>.csv unless every rank's record is whole, in both run loops"
else
    echo "FAIL: main_file.c: $nw anytime_record_whole() in the run loops (expected 2), or the drop ignores it"; FAIL=1
fi
rm -rf "$ATD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1np. HPCOPT_SHADE_NP0  (eLSHADE+'s initial population from the"
echo "     environment, experimental: the parser, the setup read, ERROR[68])"
echo "==================================================================="
# shade starts from 18*nvar individuals and that is NOT an input field, on
# purpose (not having to tune it is part of the algorithm); HPCOPT_SHADE_NP0
# replaces it for experiments (src/method_module/shade_np0.c). test_shade_np0.c
# holds the parser to "a decimal integer from 4 to 1e9 and nothing else", the
# setup read to "shade only, read once", an invalid value for shade to
# ERROR[68] with exit code 68, and another method to one WARNING and no effect.
# Source assertions: the query is called once, in shade.f90, whose 18*nvar line
# stays the line it was (the unset branch); COSHADE never asks; the setup reads
# the variable once; the logfile line follows initprintfile. The runs (the line,
# the population, shade_np0 in the merged files, bit-identity unset) are the
# integration checks of the record.
( FAIL=0; load_gate_env || exit 1
NPD=$(mktemp -d)
NP_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized"
if gcc -O0 -Wall -o "$NPD/test_shade_np0" test_shade_np0.c ../src/method_module/shade_np0.c \
       $NP_INC 2> "$NPD/build.log"; then
    "$NPD/test_shade_np0" || FAIL=1
else
    echo "FAIL: test_shade_np0.c did not build"; head -20 "$NPD/build.log" | sed 's/^/      /'; FAIL=1
fi
ESS=../src/method_module_fortran/eSS
n=$(grep -c 'hpcopt_shade_np0(np0_env)' $ESS/shade.f90)
if [ "$n" = 1 ] && grep -qE '^[[:space:]]*opts1%globaloptions%dim_refset = 18 \* common_vars%nvar$' $ESS/shade.f90; then
    echo "ok  : shade.f90 asks for the override once, and keeps its 18*nvar line for the unset case"
else
    echo "FAIL: shade.f90: $n call(s) of hpcopt_shade_np0, or the 18*nvar line is gone"; FAIL=1
fi
if grep -qi 'hpcopt_shade_np0' $ESS/coshade.f90 $ESS/coshade_init.f90; then
    echo "FAIL: COSHADE reads HPCOPT_SHADE_NP0; the override is shade's only"; FAIL=1
else
    echo "ok  : COSHADE does not read the override"
fi
if [ "$(grep -cE '^[[:space:]]*hpcopt_shade_np0_refresh\(exp\);' ../src/setup_benchmarks_HPC.c)" = 1 ]; then
    echo "ok  : HPCOPT_SHADE_NP0 is read once, at setup (setup_benchmark_hpc)"
else
    echo "FAIL: setup_benchmark_hpc does not read HPCOPT_SHADE_NP0 exactly once"; FAIL=1
fi
if awk '/CALL initprintfile\(/ { i = NR } /CALL printshadenp0\(exp1, np0_env\)/ { c = NR }
        END { exit !(i && c && i < c) }' $ESS/shade.f90; then
    echo "ok  : the logfile line is written after initprintfile, when the logfile exists"
else
    echo "FAIL: shade.f90 does not call printshadenp0 after initprintfile"; FAIL=1
fi
rm -rf "$NPD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1c. eSS CORE UNIT TESTS  (Fortran, real module sources)"
echo "==================================================================="
( FAIL=0; load_gate_env || exit 1
ESSD=$(mktemp -d)
cp ../src/method_module_fortran/eSS/scattersearchtypes.f90 \
   ../src/method_module_fortran/eSS/qsort_mod.f90 \
   ../src/method_module_fortran/eSS/common_functions.f90 \
   ../src/method_module_fortran/eSS/coshade_profiles.f90 \
   ../src/method_module_fortran/eSS/coshade_init.f90 \
   ../src/method_module_fortran/eSS/funcevalinterface.f90 \
   test_qsort_ind.f90 test_finish_xbest.f90 test_omp_reduction.f90 \
   test_solutionset_copy.f90 test_nlc_penalty.f90 test_nlc_stubs.c \
   test_nan_include.f90 test_eval_failed.f90 test_strata.f90 test_rand_index.f90 \
   test_solver_roulette.f90 test_coshade_donors.f90 test_bound_rules.f90 test_donor_stubs.c \
   test_coshade_profiles.f90 test_coshade_np0.f90 \
   test_coshade_lineage.f90 test_coshade_adapt.f90 \
   test_de_crossover.f90 \
   test_shade_sizes.f90 test_shade_lpsr.f90 test_shade_roulette.f90 \
   test_shade_archive.f90 test_shade_success_lists.f90 test_shade_ls_point.f90 \
   test_misqp_exitflag.f90 test_threshold_local.f90 \
   test_misqp_mapping.f90 test_misqp_eval_cap.f90 \
   test_misqp_fd.f90 test_misqp_stubs.c test_initbestvars.f90 \
   "$ESSD"/ 2>/dev/null
# The tests that link test_donor_stubs.c run against an RNG that returns a
# constant 0.0, which is what makes the draw deterministic -- and what makes a
# rejection loop that loses its guard spin FOREVER instead of failing. A hang on
# the login node is not a test result, so those runs are bounded.
run_bounded() {         # $1 = label, $2 = binary
    timeout 120 "$2"
    rc=$?
    if [ "$rc" -eq 124 ]; then
        echo "FAIL: $1 timed out after 120s (a rejection loop that never exits)"
        FAIL=1
    elif [ "$rc" -ne 0 ]; then
        FAIL=1
    fi
}
# -fcheck=bounds is the point of the first one: what it guards reads and writes
# past the end of a one-element array, which is silent without it.
if ( cd "$ESSD" && gfortran -fcheck=bounds -std=legacy -cpp -o tq \
        scattersearchtypes.f90 qsort_mod.f90 test_qsort_ind.f90 >/dev/null 2>&1 ); then
    "$ESSD"/tq || FAIL=1
else
    echo "FAIL: test_qsort_ind.f90 did not build"; FAIL=1
fi
# S6 and the xbest broadcast. finalize_algorithm lives in
# scattersearchfunctions.f90, whose module chain cannot be linked into a unit
# test, so extract it VERBATIM -- as this file already does with
# generate_settings_coshade. A copy of the gate would stay green while the
# shipped one rotted.
: > "$ESSD"/finalize_algorithm.inc
for r in finalize_algorithm initlocaloptions; do
    awk -v s="$r" '
        (!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*[(]") { p = 1 }
        p { print }
        p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$")  { p = 0 }
    ' ../src/method_module_fortran/eSS/scattersearchfunctions.f90 \
        >> "$ESSD"/finalize_algorithm.inc
    echo "" >> "$ESSD"/finalize_algorithm.inc
done
if [ "$(grep -c 'END SUBROUTINE' "$ESSD"/finalize_algorithm.inc)" -ne 2 ]; then
    echo "FAIL: finalize_algorithm/initlocaloptions not found in scattersearchfunctions.f90"; FAIL=1
elif ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
       gfortran -ffree-line-length-none -std=legacy -cpp -o tx \
        scattersearchtypes.f90 common_functions.f90 test_finish_xbest.f90 \
        test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tx || FAIL=1
else
    echo "FAIL: test_finish_xbest.f90 did not build"; FAIL=1
fi
# The init point, and an F0 that is allocated and empty at the same time.
# Extracted verbatim for the same reason as finalize_algorithm above.
# -fcheck=bounds is the whole point: what the unfixed subroutine did was read
# X0(:,0), one column before the array, and without the check that read is
# silent -- in the binary it landed on a block that had just been freed, which
# is how AddressSanitizer found it in task 6.6.
awk '
    (!p) && $0 ~ /^[ \t]*SUBROUTINE initbestvars[ \t]*[(]/ { p = 1 }
    p { print }
    p && $0 ~ /^[ \t]*END SUBROUTINE initbestvars[ \t]*$/  { p = 0 }
' ../src/method_module_fortran/eSS/scattersearchfunctions.f90 \
    > "$ESSD"/initbestvars.inc
if [ "$(grep -c 'END SUBROUTINE initbestvars' "$ESSD"/initbestvars.inc)" -ne 1 ]; then
    echo "FAIL: initbestvars not found in scattersearchfunctions.f90"; FAIL=1
elif ( cd "$ESSD" && gfortran -fcheck=bounds -ffree-line-length-none \
        -std=legacy -cpp -o tib scattersearchtypes.f90 test_initbestvars.f90 \
        >/dev/null 2>&1 ); then
    "$ESSD"/tib || FAIL=1
else
    echo "FAIL: test_initbestvars.f90 did not build"; FAIL=1
fi
# Compiling proves nothing here: the clause reads the same to the compiler
# whether it is a directive or a comment. Only running it with threads does.
if ( cd "$ESSD" && gfortran -fopenmp -O2 -std=legacy -cpp -o to \
        test_omp_reduction.f90 >/dev/null 2>&1 ); then
    OMP_NUM_THREADS=4 "$ESSD"/to || FAIL=1
else
    echo "FAIL: test_omp_reduction.f90 did not build"; FAIL=1
fi
if ( cd "$ESSD" && gfortran -std=legacy -o tc test_solutionset_copy.f90 >/dev/null 2>&1 ); then
    "$ESSD"/tc || FAIL=1
else
    echo "FAIL: test_solutionset_copy.f90 did not build"; FAIL=1
fi
# The constraint vector, end to end through the real ssm_evalfc. -fcheck=bounds
# again: undersized, the copy into outt%nlc is a shape mismatch, and without the
# check it is silent.
if ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tn \
        scattersearchtypes.f90 common_functions.f90 funcevalinterface.f90 \
        test_nlc_penalty.f90 test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tn || FAIL=1
else
    echo "FAIL: test_nlc_penalty.f90 did not build"; FAIL=1
fi
# What ssm_evalfc does with a NaN, which no comparison against NAN can detect.
if ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
     gfortran -std=legacy -cpp -o tnan \
        scattersearchtypes.f90 common_functions.f90 funcevalinterface.f90 \
        test_nan_include.f90 test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tnan || FAIL=1
else
    echo "FAIL: test_nan_include.f90 did not build"; FAIL=1
fi
# ONE definition of a failed evaluation, and the two decisions that ride on it.
# The predicate is exercised directly; ssm_evalfc is the real one; and
# check_stopping_criteria is extracted VERBATIM from scattersearchfunctions.f90
# -- its module chain cannot be linked into a unit test, and a copy of the VTR
# test would stay green while the shipped one rotted. Same reason as
# finalize_algorithm and generate_settings_coshade above.
awk '/^    FUNCTION check_stopping_criteria /,/^    END FUNCTION check_stopping_criteria/' \
    ../src/method_module_fortran/eSS/scattersearchfunctions.f90 \
    > "$ESSD"/check_stopping_criteria.inc
if [ "$(grep -c 'END FUNCTION check_stopping_criteria' "$ESSD"/check_stopping_criteria.inc)" -ne 1 ]; then
    echo "FAIL: check_stopping_criteria not found in scattersearchfunctions.f90"; FAIL=1
elif ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
       gfortran -std=legacy -cpp -o tef \
        scattersearchtypes.f90 common_functions.f90 funcevalinterface.f90 \
        test_eval_failed.f90 test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tef || FAIL=1
else
    echo "FAIL: test_eval_failed.f90 did not build"; FAIL=1
fi
if ( cd "$ESSD" && gfortran -std=legacy -o ts test_strata.f90 >/dev/null 2>&1 ); then
    "$ESSD"/ts || FAIL=1
else
    echo "FAIL: test_strata.f90 did not build"; FAIL=1
fi
# The index a uniform draw in [0,1) turns into. CEILING(r*n) is 0 when the RNG
# returns exactly 0.0, and 0 is one slot in front of every 1-based array here.
if ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tri \
        scattersearchtypes.f90 common_functions.f90 \
        test_rand_index.f90 test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tri || FAIL=1
else
    echo "FAIL: test_rand_index.f90 did not build"; FAIL=1
fi
# G8: the donor draw shade and coshade share. coshade used to strike pbest off
# both draws and i off the pbest draw, which biases the choice the harder LPSR
# shrinks the population. Its own stub: test_nlc_stubs.c returns a constant 0.0
# from the RNG, which would spin the rejection loops forever -- so the two stub
# objects must never be linked together.
if ( cd "$ESSD" && gcc -c test_donor_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tdd \
        scattersearchtypes.f90 common_functions.f90 \
        test_coshade_donors.f90 test_donor_stubs.o >/dev/null 2>&1 ); then
    run_bounded test_coshade_donors "$ESSD"/tdd
else
    echo "FAIL: test_coshade_donors.f90 did not build"; FAIL=1
fi
# Phase 11, Task 2: the five bound rules, rule 5 == shadebounds_.
if ( cd "$ESSD" && gcc -c test_donor_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tbr \
        scattersearchtypes.f90 common_functions.f90 test_bound_rules.f90 test_donor_stubs.o >/dev/null 2>&1 ); then
    run_bounded "test_bound_rules" "$ESSD/tbr"
else
    echo "FAIL: test_bound_rules.f90 did not build"; FAIL=1
fi
# Phase 11, Task 3: profile draws inside their ranges, class-gated derivative arm,
# 12-double round trip, distinct config ids.
if ( cd "$ESSD" && gcc -c test_donor_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tcp \
        scattersearchtypes.f90 common_functions.f90 coshade_profiles.f90 \
        test_coshade_profiles.f90 test_donor_stubs.o >/dev/null 2>&1 ); then
    run_bounded "test_coshade_profiles" "$ESSD/tcp"
else
    echo "FAIL: test_coshade_profiles.f90 did not build"; FAIL=1
fi
# Phase 11, Task 4: NP0 by evaluations / time / floor, and the probe median.
if ( cd "$ESSD" && gcc -c test_donor_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tnp \
        scattersearchtypes.f90 common_functions.f90 coshade_profiles.f90 coshade_init.f90 \
        test_coshade_np0.f90 test_donor_stubs.o >/dev/null 2>&1 ); then
    run_bounded "test_coshade_np0" "$ESSD/tnp"
else
    echo "FAIL: test_coshade_np0.f90 did not build"; FAIL=1
fi
# Phase 11, Task 6: the lineage reception rule and the master's adaptation
# decision, extracted VERBATIM from coshade_cooperation.f90 (its MPI half
# cannot be linked here).
: > "$ESSD"/coshade_pure.inc
for r in coshade_lineage_receive coshade_adapt_decision; do
    awk -v s="$r" '
        (!p) && $0 ~ ("^[ \t]*(PURE[ \t]+)?SUBROUTINE " s "[ \t]*[(]") { p = 1 }
        p { print }
        p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$")  { p = 0 }
    ' ../src/method_module_fortran/eSS/coshade_cooperation.f90 >> "$ESSD"/coshade_pure.inc
    echo "" >> "$ESSD"/coshade_pure.inc
done
if [ "$(grep -c 'END SUBROUTINE' "$ESSD"/coshade_pure.inc)" -ne 2 ]; then
    echo "FAIL: coshade_lineage_receive/coshade_adapt_decision not found in coshade_cooperation.f90"; FAIL=1
else
    # the constants the two routines name, taken from the module header the same way
    sed -n '/INTEGER, PARAMETER :: COSHADE_RECV_LINEAGE/,/COSHADE_ADAPT_REFUSE = 4, COSHADE_ADAPT_SECOND = 5/p' \
        ../src/method_module_fortran/eSS/coshade_cooperation.f90 > "$ESSD"/coshade_pure_consts.inc
    for T in test_coshade_lineage test_coshade_adapt; do
        if ( cd "$ESSD" && gfortran -fcheck=bounds -std=legacy -cpp -o "t_$T" scattersearchtypes.f90 "$T.f90" >/dev/null 2>&1 ); then
            run_bounded "$T" "$ESSD/t_$T"
        else
            echo "FAIL: $T.f90 did not build"; FAIL=1
        fi
    done
fi
# The DE trial vector. combine_differential_evolution wrote new_comb only where
# the crossover draw succeeded and had no ELSE, so ~30% of every trial vector
# was whatever the fresh ALLOCATE found in memory -- and the run evaluated it
# (task 6.2, finding 2). Extracted VERBATIM with check_vector_in_hyper_bounds,
# which it now calls and which the test needs as the real one: a copy of either
# would stay green while the shipped pair rotted. -fcheck=bounds is load
# bearing -- one case sizes new_comb from common_vars%nrand = 1 and writes
# rows 1..nvar, which is silent without it. Same scripted-RNG stub and the same
# 120 s bound as the donor test: a rejection loop that lost its guard would
# spin forever on a constant RNG. And on a population too small for the draw:
# the five donors need DE_MIN_POPULATION = 6 members, and with 1 to 5 the loops
# had no legal value at all -- the saCDE/hyper hang of block 1de. The kernel
# now keeps every parent and draws nothing there, which the test holds for
# 0..5 members and every strategy.
: > "$ESSD"/combine_de.inc
for r in combine_differential_evolution check_vector_in_hyper_bounds; do
    awk -v s="$r" '
        (!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*[(]") { p = 1 }
        p { print }
        p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$")  { p = 0 }
    ' ../src/method_module_fortran/eSS/scattersearchfunctions.f90 \
        >> "$ESSD"/combine_de.inc
    echo "" >> "$ESSD"/combine_de.inc
done
if [ "$(grep -c 'END SUBROUTINE' "$ESSD"/combine_de.inc)" -ne 2 ]; then
    echo "FAIL: combine_differential_evolution/check_vector_in_hyper_bounds not found in scattersearchfunctions.f90"; FAIL=1
elif ( cd "$ESSD" && gcc -c test_donor_stubs.c >/dev/null 2>&1 && \
       gfortran -fcheck=bounds -ffree-line-length-none -std=legacy -cpp -o tde \
        scattersearchtypes.f90 common_functions.f90 \
        test_de_crossover.f90 test_donor_stubs.o >/dev/null 2>&1 ); then
    run_bounded test_de_crossover "$ESSD"/tde
else
    echo "FAIL: test_de_crossover.f90 did not build"; FAIL=1
fi
# THE TIME-TO-VTR LATCH AND THE STOPS MUST AGREE. Source assertions, because
# what went wrong is an ORDER between two routines whose module chain cannot be
# linked into a unit test. finalize_algorithm runs the <finish> polish AFTER
# the last stoppingcriteriamodule, which is the only other caller of
# printcheckvtr; a solve whose polish was what first beat the target therefore
# printed "TOTAL TIME TO REACH VTR : not reach" about a solve that did reach it
# (4 of 720 solves in task 6.2, 21 at 2nx3 in task 6.3). And the target test in
# that same block was the one of the three that used a STRICT inequality --
# check_stopping_criteria says .LE. and printcheckvtr_ says `VTR >= best`.
SSF=../src/method_module_fortran/eSS/scattersearchfunctions.f90
if awk '
      /^[ \t]*SUBROUTINE finalize_algorithm/ { p = 1 }
      p && /CALL printcheckvtr\(/           { found = 1 }
      /^[ \t]*END SUBROUTINE finalize_algorithm/ { p = 0 }
      END { exit(found ? 0 : 1) }
   ' "$SSF"; then
    echo "ok  : finalize_algorithm stamps the VTR latch after its final polish"
else
    echo "FAIL: finalize_algorithm does not CALL printcheckvtr -- a solve whose"
    echo "      <finish> polish first beats the target reports 'not reach'"
    FAIL=1
fi
if grep -n '\.LT\. *problem1%vtr' "$SSF" >/dev/null 2>&1; then
    echo "FAIL: a strict '.LT. problem1%vtr' target test is back in $SSF;"
    echo "      check_stopping_criteria and printcheckvtr_ both use .LE."
    grep -n '\.LT\. *problem1%vtr' "$SSF" | sed 's/^/      /'
    FAIL=1
else
    echo "ok  : every problem1%vtr target test is non-strict, like the C latch"
fi
# THE EMPTY START SET, ON BOTH STAGES. baadc8c guarded stage_2 of
# ssm_local_filters against a start set with no columns -- minloc of an empty
# array is 0, and X0 = startset%x(:,0) reads one column before the array, which
# AddressSanitizer caught on every rank of saCeSS and aCeSS_dist in task 6.7.
# The stage_1 branch beside it still did minval/minloc(startset%fpen) on the
# same set, and it is reachable: stage_1 is the FIRST local search of a run,
# fbest(1) is INFINITE then, and minval of an empty array is +HUGE -- which IS
# less than Inf, so the branch that reads column 0 is the one taken. The guard
# is therefore settled ONCE above the stage split, and both branches read the
# same decision. Source assertions because ssm_local_filters calls
# call_local_solver, ssm_evalfc and eight printers: its module chain cannot be
# linked into a unit test, and a copy of it would rot.
LSF=../src/method_module_fortran/eSS/localsolvers/localsolver.f90
if awk '
      /^[ \t]*SUBROUTINE ssm_local_filters/                  { p = 1 }
      p && /startset_usable = \.FALSE\./                     { set = NR }
      p && /if \(local_solver_var%stage_1 \.eq\. 1\) then/ && !first { first = NR }
      /^[ \t]*END SUBROUTINE ssm_local_filters/              { p = 0 }
      END { exit((set > 0 && first > 0 && set < first) ? 0 : 1) }
   ' "$LSF"; then
    echo "ok  : the start-set guard is settled above the stage_1/stage_2 split"
else
    echo "FAIL: ssm_local_filters does not settle startset_usable before the"
    echo "      stage_1 branch -- stage_1 indexes the start set unguarded"
    FAIL=1
fi
if awk '
      /^[ \t]*SUBROUTINE ssm_local_filters/       { p = 1 }
      p && /run_has_no_evaluable_point\(F0\)/     { found = 1 }
      /^[ \t]*END SUBROUTINE ssm_local_filters/   { p = 0 }
      END { exit(found ? 0 : 1) }
   ' "$LSF"; then
    echo "ok  : and no local search is started from a non-evaluable incumbent"
else
    echo "FAIL: ssm_local_filters does not test run_has_no_evaluable_point(F0):"
    echo "      the fallback hands the local solver HUGE at a point nobody"
    echo "      could evaluate"
    FAIL=1
fi
# THE PER-SOLVE TOPOLOGY LEAK AND THE NON-CONFORMING MIGRATION ASSIGNMENT
# (task 6.7). Source assertions: the first needs a leak checker and the second
# needs a bounds-checked cooperative run on more than one rank, and neither is
# available in the login gate -- they are measured by the phase-6 ASan campaign
# instead. What is checked here is that the two cures are still in place.
PFC=../src/method_module/parallel_functions.c
if awk '
      /^int createtopology_\(void \*exp_\)\{/          { p = 1 }
      p && /destroy_topology\(&exp->execution\.topology\)/ && !mal { rel = 1 }
      p && /malloc\(/ && !mal                          { mal = NR }
      p && /^\}/                                      { p = 0 }
      END { exit(rel ? 0 : 1) }
   ' "$PFC"; then
    echo "ok  : createtopology_ releases the previous topology before building one"
else
    echo "FAIL: createtopology_ mallocs left/rigth without releasing the pair the"
    echo "      previous solve built -- one leaked pair per solve of a sweep"
    FAIL=1
fi
if grep -q 'destroy_topology(&exp->execution.topology)' \
        ../src/method_module/structure_paralleltestbed.c; then
    echo "ok  : and destroyexp releases the last one"
else
    echo "FAIL: destroyexp does not call destroy_topology: the topology the final"
    echo "      solve built is never freed"
    FAIL=1
fi
PSF=../src/method_module_fortran/eSS/parallelscattersearchfunctions.f90
if grep -q 'resultcomp = ((' "$PSF"; then
    echo "FAIL: the array form of the resultcomp assignment is back in $PSF;"
    echo "      it assigns an extent-dim_refset expression to an extent-1 array"
    echo "      and aborts any bounds-checked build at the first migration"
    FAIL=1
elif grep -q 'resultcomp(1) = ((' "$PSF"; then
    echo "ok  : the migration improvement is computed on element 1, conformably"
else
    echo "FAIL: neither form of the resultcomp assignment found in $PSF"
    FAIL=1
fi
# D-B: the <solver> the input configured must survive generate_settings_coshade,
# which used to draw one at random for every coshade slave regardless of it. The
# subroutine lives in parallelscattersearchfunctions.f90, whose whole body is
# inside #ifdef MPI2 and needs the MPI module plus most of the C side to link,
# so extract it verbatim rather than test a copy of it: a copy would stay green
# while the shipped subroutine rotted.
awk '/^    SUBROUTINE generate_settings_coshade/,/^    END SUBROUTINE generate_settings_coshade/' \
    ../src/method_module_fortran/eSS/parallelscattersearchfunctions.f90 \
    > "$ESSD"/generate_settings_coshade.inc
if [ ! -s "$ESSD"/generate_settings_coshade.inc ]; then
    echo "FAIL: generate_settings_coshade not found in parallelscattersearchfunctions.f90"; FAIL=1
elif ( cd "$ESSD" && gfortran -fcheck=bounds -std=legacy -cpp -o tsr \
        scattersearchtypes.f90 common_functions.f90 test_solver_roulette.f90 >/dev/null 2>&1 ); then
    "$ESSD"/tsr || FAIL=1
else
    echo "FAIL: test_solver_roulette.f90 did not build"; FAIL=1
fi
# S1/S9: the sizes the SHADE kernel derives from NP. H is the one that matters
# (one slot is written per generation, so H = NP/10 froze the memory at its 0.5
# seed); pbest and the archive bound differ from eLSHADE+ by one slot and are
# recomputed on every LPSR shrink, so the drift is systematic.
if ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tds \
        scattersearchtypes.f90 common_functions.f90 \
        test_shade_sizes.f90 test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tds || FAIL=1
else
    echo "FAIL: test_shade_sizes.f90 did not build"; FAIL=1
fi
# S2/S9: LPSR follows whichever budget binds. The old size came from the wall
# clock alone, and problem_specifications fills an unset budget with 1e12 -- so
# on an evaluation-bound run the ratio was ~0 and the population never shrank.
if ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tdl \
        scattersearchtypes.f90 common_functions.f90 \
        test_shade_lpsr.f90 test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tdl || FAIL=1
else
    echo "FAIL: test_shade_lpsr.f90 did not build"; FAIL=1
fi
# S3: the adaptive roulette weights, the "+" of eLSHADE+. The Fortran drew the
# local solver with w1 = w2 = 1/3 constants and never re-weighted the arm that
# ran, so a solver that never improved fbest kept a third of the local calls for
# the whole run, and one that improved every time got no more than a third.
if ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tdr \
        scattersearchtypes.f90 common_functions.f90 \
        test_shade_roulette.f90 test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tdr || FAIL=1
else
    echo "FAIL: test_shade_roulette.f90 did not build"; FAIL=1
fi
# S4/S5/S8 and the success lists of one generation: the archive bookkeeping the
# two SHADE kernels share. current_size_archive is the size of the donor choice
# set (draw_donors draws point2 over dim_refset + current_size_archive), so it
# has to be the number of columns the archive really has -- it was one short in
# both kernels, duplicates piled up, and the surplus survived an LPSR shrink.
# The success lists are the other half: coshade pre-allocated them with H
# uninitialised slots that the real successes were appended behind.
#
# add_archive and the rest live inside modshade / modcoshade, whose module chain
# (scattersearchfunctions, localsolver, parallelscattersearchfunctions, MPI)
# cannot be linked into a unit test. So extract them VERBATIM -- as this file
# already does with generate_settings_coshade -- and compile the SAME two tests
# against each kernel: a copy of the routines would stay green while the shipped
# ones rotted, and the two kernels have drifted apart before.
extract_adapt_routines() {      # $1 = kernel source, $2 = output .inc
    : > "$2"
    for r in dynamicArray_add_element dynamicArray2_add_element add_archive \
             trim_archive reset_success_lists create_adapt_vars \
             destroy_adapt_vars apply_update_solution_adapt; do
        awk -v s="$r" '
            (!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*\\(") { p = 1 }
            p { print }
            p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$")  { p = 0 }
        ' "$1" >> "$2"
        echo "" >> "$2"
    done
    [ "$(grep -c 'END SUBROUTINE' "$2")" -eq 8 ]
}
for KERNEL in shade coshade; do
    KDEF=
    [ "$KERNEL" = coshade ] && KDEF=-DKERNEL_COSHADE
    if ! extract_adapt_routines "../src/method_module_fortran/eSS/$KERNEL.f90" \
                                "$ESSD/kernel_adapt.inc"; then
        echo "FAIL: the 8 adaptive routines are not all in $KERNEL.f90"; FAIL=1
        continue
    fi
    for T in test_shade_archive test_shade_success_lists; do
        if ( cd "$ESSD" && gcc -c test_donor_stubs.c >/dev/null 2>&1 && \
             gfortran -fcheck=bounds -std=legacy -cpp $KDEF -o "t_${T}_${KERNEL}" \
                scattersearchtypes.f90 common_functions.f90 \
                "$T.f90" test_donor_stubs.o >/dev/null 2>&1 ); then
            run_bounded "$T ($KERNEL)" "$ESSD/t_${T}_${KERNEL}"
        else
            echo "FAIL: $T.f90 did not build against $KERNEL.f90"; FAIL=1
        fi
    done
done
# S7: where the local search starts and which refset row its result replaces.
# ssm_local_filters and the three helpers it calls live in localsolver.f90,
# whose module chain (dhc_mod, misqp_interface, the MPI C side) cannot be linked
# into a unit test either -- so extract them VERBATIM as well. The stubbed
# call_local_solver records the point it is handed; the real ssm_evalfc and the
# real distance/sort helpers do the rest.
: > "$ESSD"/ssm_local_filters.inc
for r in transform_norm matrix_eucl_dist ssm_isdif2 ssm_local_filters; do
    awk -v s="$r" '
        (!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*[(]") { p = 1 }
        p { print }
        p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$")  { p = 0 }
    ' ../src/method_module_fortran/eSS/localsolvers/localsolver.f90 \
        >> "$ESSD"/ssm_local_filters.inc
    echo "" >> "$ESSD"/ssm_local_filters.inc
done
if [ "$(grep -c 'END SUBROUTINE' "$ESSD"/ssm_local_filters.inc)" -ne 4 ]; then
    echo "FAIL: ssm_local_filters and its 3 helpers are not all in localsolver.f90"; FAIL=1
elif ( cd "$ESSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
       gfortran -fcheck=bounds -ffree-line-length-none -std=legacy -cpp -o tlp \
          scattersearchtypes.f90 qsort_mod.f90 common_functions.f90 funcevalinterface.f90 \
          test_shade_ls_point.f90 test_nlc_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tlp || FAIL=1
else
    echo "FAIL: test_shade_ls_point.f90 did not build"; FAIL=1
fi
# L4: call_misqp's own exitflag test. `fval .NE. NAN` is always TRUE under
# IEEE (a comparison against NaN, including this one, is always false) and
# `fval .NE. INF` only ever caught +infinity, never -infinity -- so a NaN,
# +infinite or -infinite misqp cost used to report exitflag = 1 (success).
# misqp_exit_status is that logic pulled out of call_misqp into its own
# function in localsolver.f90; extract it VERBATIM, as ssm_local_filters above
# already does with the same file, so a copy of the function cannot stay green
# while the shipped one rotted.
awk '/^    FUNCTION misqp_exit_status/,/^    END FUNCTION misqp_exit_status/' \
    ../src/method_module_fortran/eSS/localsolvers/localsolver.f90 \
    > "$ESSD"/misqp_exit_status.inc
if [ ! -s "$ESSD"/misqp_exit_status.inc ]; then
    echo "FAIL: misqp_exit_status not found in localsolver.f90"; FAIL=1
elif ( cd "$ESSD" && gfortran -cpp -std=legacy -o tme \
        scattersearchtypes.f90 test_misqp_exitflag.f90 >/dev/null 2>&1 ); then
    "$ESSD"/tme || FAIL=1
else
    echo "FAIL: test_misqp_exitflag.f90 did not build"; FAIL=1
fi
# L5: the constraint vector misqp hands the MISQP library. MISQP takes the
# equalities first and then inequalities in the form g(x) >= 0; the eSS bounds
# the raw vector the benchmark returns with CL <= nlc <= CU. RUN_MISQP handed
# over the RAW vector, so on the MINLP template (cl = -inf, cu = 8,10,5) MISQP
# was told "nlc >= 0" -- true everywhere in the box -- and the constraints were
# invisible to it. misqp_constraint_map/misqp_map_constraints are the
# translation, extracted VERBATIM like misqp_exit_status above.
: > "$ESSD"/misqp_constraint_map.inc
for r in misqp_constraint_map misqp_map_constraints; do
    awk -v s="$r" '
        (!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*[(]") { p = 1 }
        p { print }
        p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$")  { p = 0 }
    ' ../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90 \
        >> "$ESSD"/misqp_constraint_map.inc
    echo "" >> "$ESSD"/misqp_constraint_map.inc
done
# misqp_continuous_count is the variable partition itself -- how many of the n
# coordinates are continuous -- which call_misqp and RUN_MISQP used to spell out
# separately. Extracted into the same .inc so the test asserts the shipped rule
# instead of recomputing it and comparing it with itself.
# misqp_max_violation is the feasibility test RUN_MISQP now keeps its best
# point by: it used to keep the best by objective value alone, which on a
# constrained problem prefers the point that breaks a constraint.
for r in misqp_continuous_count misqp_max_violation; do
    awk -v s="$r" '
        (!p) && $0 ~ ("^[ 	]*FUNCTION " s "[ 	]*[(]") { p = 1 }
        p { print }
        p && $0 ~ ("^[ 	]*END FUNCTION " s "[ 	]*$")  { p = 0 }
    ' ../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90 \
        >> "$ESSD"/misqp_constraint_map.inc
    echo "" >> "$ESSD"/misqp_constraint_map.inc
done
if [ "$(grep -c 'END SUBROUTINE' "$ESSD"/misqp_constraint_map.inc)" -ne 2 ] || \
   [ "$(grep -c 'END FUNCTION' "$ESSD"/misqp_constraint_map.inc)" -ne 2 ]; then
    echo "FAIL: misqp_constraint_map, misqp_map_constraints,"
    echo "      misqp_continuous_count and misqp_max_violation are not all in"
    echo "      misqp_interface.f90"
    FAIL=1
elif ( cd "$ESSD" && gfortran -fcheck=bounds -cpp -std=legacy -o tmm \
        scattersearchtypes.f90 test_misqp_mapping.f90 >/dev/null 2>&1 ); then
    "$ESSD"/tmm || FAIL=1
else
    echo "FAIL: test_misqp_mapping.f90 did not build"; FAIL=1
fi
# L6: the dimension-dependent floor under misqp's evaluation cap (task 2.9).
# One finite-difference gradient costs ncont+1 evaluations and misqp cannot
# step without it, so an <evalmax> below that does not shorten the search -- it
# makes misqp return its starting point. Extracted VERBATIM.
awk '/^    FUNCTION misqp_effective_eval_cap/,/^    END FUNCTION misqp_effective_eval_cap/' \
    ../src/method_module_fortran/eSS/localsolvers/localsolver.f90 \
    > "$ESSD"/misqp_eval_cap.inc
# The function returns LS_NO_EVAL_CAP for a non-positive cap -- 0 is "no
# evaluation cap" and not a cap of zero -- so the sentinel's declaration is
# extracted with it, and the test asserts the value the shipped module uses.
grep '^    INTEGER, PARAMETER :: LS_NO_EVAL_CAP' \
    ../src/method_module_fortran/eSS/localsolvers/localsolver.f90 \
    > "$ESSD"/misqp_eval_cap_decl.inc
if [ ! -s "$ESSD"/misqp_eval_cap.inc ] || [ ! -s "$ESSD"/misqp_eval_cap_decl.inc ]; then
    echo "FAIL: misqp_effective_eval_cap or LS_NO_EVAL_CAP not found in localsolver.f90"
    FAIL=1
elif ( cd "$ESSD" && gfortran -cpp -std=legacy -o tmc \
        test_misqp_eval_cap.f90 >/dev/null 2>&1 ); then
    "$ESSD"/tmc || FAIL=1
else
    echo "FAIL: test_misqp_eval_cap.f90 did not build"; FAIL=1
fi
# L7: misqp's finite-difference gradient against a neighbour that cannot be
# evaluated. feps is then DBL_MAX and (feps - f) / 1e-7 OVERFLOWS to +infinity,
# which MISQP would take for a derivative and step along. misqp is the one local
# solver that evaluates straight from Fortran, so nothing between it and the
# objective catches the value -- and the run-time budget guard now reports that
# same sentinel for every point it refuses once <maxtime> is spent. Extracted
# VERBATIM, like misqp_exit_status and check_stopping_criteria above.
awk '/^SUBROUTINE evaluate_gradient /,/^END SUBROUTINE evaluate_gradient/' \
    ../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90 \
    > "$ESSD"/evaluate_gradient.inc
# and the clamp RUN_MISQP applies to MISQP's iterate (natural coordinates, Task 5),
# the step rule both gradient helpers share, and the OpenMP helper itself (the
# one AMIGO problems take): the test runs both helpers on a narrow box.
awk '/^SUBROUTINE misqp_clamp_iterate/,/^END SUBROUTINE misqp_clamp_iterate/' \
    ../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90 \
    > "$ESSD"/misqp_clamp_iterate.inc
awk '/^INTEGER FUNCTION misqp_fd_direction/,/^END FUNCTION misqp_fd_direction/' \
    ../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90 \
    > "$ESSD"/misqp_fd_direction.inc
awk '/^SUBROUTINE evaluate_gradient_parallel /,/^END SUBROUTINE evaluate_gradient_parallel/' \
    ../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90 \
    > "$ESSD"/evaluate_gradient_parallel.inc
if [ "$(grep -c '^END SUBROUTINE evaluate_gradient' "$ESSD"/evaluate_gradient.inc)" -ne 1 ]; then
    echo "FAIL: evaluate_gradient not found in misqp_interface.f90"; FAIL=1
elif [ "$(grep -c '^END SUBROUTINE misqp_clamp_iterate' "$ESSD"/misqp_clamp_iterate.inc)" -ne 1 ]; then
    echo "FAIL: misqp_clamp_iterate not found in misqp_interface.f90"; FAIL=1
elif [ "$(grep -c '^END FUNCTION misqp_fd_direction' "$ESSD"/misqp_fd_direction.inc)" -ne 1 ]; then
    echo "FAIL: misqp_fd_direction not found in misqp_interface.f90"; FAIL=1
elif [ "$(grep -c '^END SUBROUTINE evaluate_gradient_parallel' "$ESSD"/evaluate_gradient_parallel.inc)" -ne 1 ]; then
    echo "FAIL: evaluate_gradient_parallel not found in misqp_interface.f90"; FAIL=1
elif ( cd "$ESSD" && gcc -c test_misqp_stubs.c >/dev/null 2>&1 && \
       gfortran -std=legacy -cpp -fopenmp -DOPENMP -o tmfd \
        scattersearchtypes.f90 common_functions.f90 test_misqp_fd.f90 \
        test_misqp_stubs.o >/dev/null 2>&1 ); then
    "$ESSD"/tmfd || FAIL=1
else
    echo "FAIL: test_misqp_fd.f90 did not build"; FAIL=1
fi
# The one number the distance filter in localsolver.f90 compares against, and
# the only local option with no way in from the outside: no <threshold_local>
# element in the XML, no field in the C local_options. Whatever ssm_default
# installs and ssm_optset carries through is what every run uses, so a merge
# edit can change it with no caller left to complain -- and that merge WAS
# commented out until 73d2c89. ssm_default, ssm_optset and create_new_opts are
# extracted VERBATIM, like finalize_algorithm and misqp_exit_status above, so a
# copy of them cannot stay green while the shipped ones rot. create_new_opts is
# a SUBROUTINE and the other two are TYPE(opts) FUNCTIONs, hence two patterns.
: > "$ESSD"/ssm_threshold.inc
awk -v s="create_new_opts" '
    (!p) && $0 ~ ("^[ \t]*SUBROUTINE " s "[ \t]*[(]") { p = 1 }
    p { print }
    p && $0 ~ ("^[ \t]*END SUBROUTINE " s "[ \t]*$")  { p = 0 }
' ../src/method_module_fortran/eSS/scattersearchfunctions.f90 \
    >> "$ESSD"/ssm_threshold.inc
echo "" >> "$ESSD"/ssm_threshold.inc
for r in ssm_default ssm_optset; do
    awk -v s="$r" '
        (!p) && $0 ~ ("^[ \t]*TYPE[(]opts[)] FUNCTION " s "[ \t]*[(]") { p = 1 }
        p { print }
        p && $0 ~ ("^[ \t]*END FUNCTION " s "[ \t]*$")  { p = 0 }
    ' ../src/method_module_fortran/eSS/scattersearchfunctions.f90 \
        >> "$ESSD"/ssm_threshold.inc
    echo "" >> "$ESSD"/ssm_threshold.inc
done
if [ "$(grep -c 'END SUBROUTINE\|END FUNCTION' "$ESSD"/ssm_threshold.inc)" -ne 3 ]; then
    echo "FAIL: create_new_opts/ssm_default/ssm_optset not all found in scattersearchfunctions.f90"
    FAIL=1
elif ( cd "$ESSD" && gfortran -fcheck=bounds -ffree-line-length-none -std=legacy -cpp -o tth \
        scattersearchtypes.f90 test_threshold_local.f90 >/dev/null 2>&1 ); then
    "$ESSD"/tth || FAIL=1
else
    echo "FAIL: test_threshold_local.f90 did not build"; FAIL=1
fi
rm -rf "$ESSD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1cs. COOPERATIVE STOP SITES  (the budget latch before the stop signal)"
echo "==================================================================="
# No modules: awk and grep over the shipped sources, nothing is built or run.
#
# WHY THIS IS A SUITE ASSERTION AND NOT A UNIT TEST. A latched run-time budget
# guard refuses every evaluation from then on, so nfuneval is frozen and NOTHING
# the cooperative stop tests can become true again -- the solve spins until the
# queue wall kills it. The cure is one line, budget_latched_stop, and it has to
# be at EVERY site that calls asynchronousstoppingcriteriaess: a site that loses
# it does not fail a test, it hangs a job on a compute node hours later. Six
# sites carry it today and this is what keeps the count at six.
#
#   scattersearchfunctions.f90        stoppingcriteriamodule              1
#   parallelscattersearchfunctions.f90  asynchronous_master_acess         1
#   acessdist.f90                     the two stop points of the loop     2
#   essm.f90                          the two stop points of the loop     2
#
# The latch must come BEFORE the call, not after: the C side skips its own
# tests on a non-zero stop but still sends the tag-200 stop signal to the other
# ranks, so a latched rank must arrive with its fin already set if it is to end
# the run the way a natural stop does.
( FAIL=0
ESSSRC=../src/method_module_fortran/eSS
TOTAL=0
for spec in "scattersearchfunctions.f90:1" \
            "parallelscattersearchfunctions.f90:1" \
            "acessdist.f90:2" \
            "essm.f90:2"; do
    f=${spec%%:*}; want=${spec##*:}
    got=$(awk '
        index($0, "budget_latched_stop(") > 0                  { latch = NR }
        index($0, "CALL asynchronousstoppingcriteriaess(") > 0 {
            calls++
            if (latch > 0 && NR - latch <= 12) guarded++
            else print "      UNGUARDED at " FILENAME ":" NR > "/dev/stderr"
        }
        END { print calls "/" guarded+0 }
    ' "$ESSSRC/$f")
    calls=${got%%/*}; guarded=${got##*/}
    TOTAL=$((TOTAL + calls))
    if [ "$calls" = "$want" ] && [ "$guarded" = "$want" ]; then
        echo "ok  : $f -- $want stop site(s), each preceded by budget_latched_stop"
    else
        echo "FAIL: $f -- expected $want stop site(s) all latched, found $calls"
        echo "      call(s) of which $guarded are preceded by budget_latched_stop"
        FAIL=1
    fi
done
if [ "$TOTAL" -eq 6 ]; then
    echo "ok  : six cooperative stop sites in total, which is all of them"
else
    echo "FAIL: $TOTAL cooperative stop sites, not 6 -- a site was added or moved"
    echo "      and this block has not been told about it"
    FAIL=1
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1d. CONSTRAINT VECTOR  (which meaning of output_function.g reaches nlc)"
echo "==================================================================="
( FAIL=0; load_gate_env || exit 1
if gcc -O0 -o "${TMPDIR:-/tmp}/test_nlc_gradient" test_nlc_gradient.c \
       ../src/method_module/evaluationinterface.c ../src/method_module/ls_budget.c ../src/output/anytime.c \
       -I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -lm 2>/dev/null; then
    "${TMPDIR:-/tmp}/test_nlc_gradient" || FAIL=1
else
    echo "FAIL: test_nlc_gradient.c did not build"; FAIL=1
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1e. eLSHADE+ REFERENCE VALUES  (Fortran numbers against the MATLAB source)"
echo "==================================================================="
# The derived sizes, the LPSR and the local-solver roulette weights, compared
# row by row against numbers taken from eLSHADEplus.m: the closed-form ones
# worked out by hand (they have no state and no RNG), the memory update from a
# MATLAB run. print_fortran_values.f90 is rebuilt HERE against the shipped
# common_functions.f90 and its fresh output is what compare.py reads, so the
# committed validation/elshade/fortran_derived.txt never decides the verdict --
# it is there so that compare.py also runs standalone.
( FAIL=0; load_gate_env || exit 1
ELSD=$(mktemp -d)
cp ../src/method_module_fortran/eSS/scattersearchtypes.f90 \
   ../src/method_module_fortran/eSS/common_functions.f90 \
   test_nlc_stubs.c elshade/print_fortran_values.f90 "$ELSD"/ 2>/dev/null
if ( cd "$ELSD" && gcc -c test_nlc_stubs.c >/dev/null 2>&1 && \
     gfortran -fcheck=bounds -std=legacy -cpp -o tpv \
        scattersearchtypes.f90 common_functions.f90 \
        print_fortran_values.f90 test_nlc_stubs.o >/dev/null 2>&1 ) && \
   "$ELSD"/tpv > "$ELSD"/fortran_derived.txt; then
    python3 elshade/compare.py elshade/fortran_out.txt "$ELSD"/fortran_derived.txt || FAIL=1
else
    echo "FAIL: print_fortran_values.f90 did not build or did not run"; FAIL=1
fi
rm -rf "$ELSD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1f. LOCAL-OPTIONS BOUNDARY  (does the run have a local search at all)"
echo "==================================================================="
# chargelocaloptions_ is the only thing that decides localoptions%empty, and it
# used to decide it on a field carrying two meanings: n1 == -1 was BOTH
# "<n1> default" and "there is no <local_options> block". Extract it verbatim,
# as the Fortran blocks above do, so a copy of the guard cannot stay green while
# the shipped one rots.
( FAIL=0; load_gate_env || exit 1
N1D=$(mktemp -d)
# Three pieces: the defines plus the sized copy (one range, up to its brace),
# the 20-byte wrapper, and the function itself.
awk '/^#define HPCOPT_FORTRAN_STR/,/^}/'     ../src/method_module/structure_paralleltestbed.c  > "$N1D"/chargelocaloptions.inc
awk '/^static void hpcopt_copy_fortran_str\(/,/^}/'     ../src/method_module/structure_paralleltestbed.c >> "$N1D"/chargelocaloptions.inc
awk '/^int chargelocaloptions_/,/^}/'     ../src/method_module/structure_paralleltestbed.c >> "$N1D"/chargelocaloptions.inc
if [ "$(grep -c '^}' "$N1D"/chargelocaloptions.inc)" -ne 3 ]; then
    echo "FAIL: hpcopt_copy_fortran_str/chargelocaloptions_ not both found in structure_paralleltestbed.c"
    FAIL=1
elif gcc -O0 -o "$N1D"/test_n1_default test_n1_default.c -I"$N1D" \
       -I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -lm 2>/dev/null; then
    "$N1D"/test_n1_default || FAIL=1
else
    echo "FAIL: test_n1_default.c did not build"; FAIL=1
fi
rm -rf "$N1D"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1g. FIDES EXIT STATUS  (what a search cut by the budget reports)"
echo "==================================================================="
# L5: the code printed for a fides local search. fides_eval_cb answers DBL_MAX
# once the budget is gone, fides sees two iterations with the same value and
# declares ftol -- so a search killed by the clock, as long as it already had a
# finite best, was logged as a convergence; the -7 recode only covered the case
# where nothing at all was evaluable. fides_final_status is that decision pulled
# out of callfides_; extract it VERBATIM, as block 1f does with
# chargelocaloptions_, so a copy of the rule cannot stay green while the shipped
# one rots.
( FAIL=0; load_gate_env || exit 1
FXD=$(mktemp -d)
awk '/^#define FIDES_NO_EVALUABLE/,/^#define FIDES_BUDGET/' \
    ../src/method_module/localsolvers.c  > "$FXD"/fides_final_status.inc
awk '/^static int fides_final_status/,/^}/' \
    ../src/method_module/localsolvers.c >> "$FXD"/fides_final_status.inc
if [ "$(grep -c '^}' "$FXD"/fides_final_status.inc)" -ne 1 ] || \
   [ "$(grep -c '^#define FIDES_' "$FXD"/fides_final_status.inc)" -ne 2 ]; then
    echo "FAIL: fides_final_status or the FIDES_* codes not found in localsolvers.c"
    FAIL=1
elif gcc -O0 -o "$FXD"/test_fides_exit test_fides_exit.c -I"$FXD" -lm 2>/dev/null; then
    "$FXD"/test_fides_exit || FAIL=1
else
    echo "FAIL: test_fides_exit.c did not build"; FAIL=1
fi
rm -rf "$FXD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1fs. FIDES SEARCH  (what a fides local search counts, and what its"
echo "      callback hands fides)"
echo "==================================================================="
# callfides_ and fides_eval_cb (localsolvers.c), extracted VERBATIM -- from the
# FIDES_* codes to the end of callfides_, plus the two helpers they call -- as
# block 1nl extracts calcr_/calcj_, and driven by a scripted fidescpp_minimize that
# makes the callbacks a search makes; what they call is linked as shipped
# (test_fides_cb.c). A search whose guard refuses part of its callbacks adds to
# the run's count, and to the anytime record's, the evaluations it made and
# nothing else; the callback answers a point the objective could not evaluate
# with +inf and a refusal with DBL_MAX and zero derivatives. Then fides itself:
# the shipped fides_wrap.cpp against the vendored libfides.a (test_fides_wrap.cpp)
# -- a trial point that cannot be evaluated is a rejected step and the search
# goes on to the minimum (it used to end there, on a gtol read off the zero
# gradient), a start point that cannot be evaluated ends the search at once, and
# the caller's stop ends it on that callback, and a cost that is not below the
# current one is never a step, whatever fides predicted (read off fides' own
# iteration table, through spdlog compiled as libfides.a was: its flags.make).
( FAIL=0; load_gate_env || exit 1
FSD=$(mktemp -d)
FS_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../lib/gsl-1.14/include"
awk '/^#define FIDES_NO_EVALUABLE/ { p = 1 } p { print } p && /^void callfides_\(/ { c = 1 } c && /^}/ { exit }' \
    ../src/method_module/localsolvers.c > "$FSD/fides_block.inc"
: > "$FSD/ls_helpers.inc"
for sig in "static void ls_bound_check(" "static void ls_check_residual_convention("; do
    awk -v s="$sig" 'index($0, s) == 1 { p = 1 } p { print } p && $0 == "}" { p = 0 }' \
        ../src/method_module/localsolvers.c >> "$FSD/ls_helpers.inc"
done
if [ "$(grep -c '^void callfides_(' "$FSD/fides_block.inc")" -ne 1 ] || \
   [ "$(grep -c '^static void fides_eval_cb(' "$FSD/fides_block.inc")" -ne 1 ] || \
   [ "$(grep -c '^}' "$FSD/ls_helpers.inc")" -ne 2 ]; then
    echo "FAIL: callfides_/fides_eval_cb or ls_bound_check/ls_check_residual_convention not found in localsolvers.c"; FAIL=1
elif gcc -O0 -I"$FSD" -o "$FSD/test_fides_cb" test_fides_cb.c ../src/method_module/evaluationinterface.c \
       ../src/method_module/ls_budget.c ../src/method_module/sampling_space.c ../src/output/anytime.c \
       ../src/method_module/ls_gn.c $FS_INC -lopenblas -lm 2> "$FSD/build.log"; then
    "$FSD/test_fides_cb" || FAIL=1
else
    echo "FAIL: test_fides_cb.c did not build"; head -20 "$FSD/build.log" | sed 's/^/      /'; FAIL=1
fi
FW_TP=../benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/ThirdParty
FW_DIR=$FW_TP/fides-cpp
if [ ! -f "$FW_DIR/build/src/libfides.a" ]; then
    echo "FAIL: $FW_DIR/build/src/libfides.a is missing (the vendored fides the CORE binary links)"; FAIL=1
elif g++ -std=c++17 -O1 -fopenmp -DFMT_LOCALE -DFMT_SHARED -DSPDLOG_COMPILED_LIB -DSPDLOG_FMT_EXTERNAL \
         -DSPDLOG_SHARED_LIB -I../include/method_module -I"$FW_DIR/include" \
         -I"$FW_DIR/build/3rd_party/src/gsl-extern/include" -I"$FW_TP/blaze" -o "$FSD/test_fides_wrap" \
         test_fides_wrap.cpp ../src/method_module/fides_wrap.cpp -L"$FW_DIR/build/src" -lfides -lspdlog -lfmt \
         -lopenblas > "$FSD/build_fw.log" 2>&1; then
    # fides logs every iteration on stdout (spdlog): only the verdicts are shown
    "$FSD/test_fides_wrap" > "$FSD/tfw.log" 2>&1; fw_rc=$?
    grep -E '^(ok  |FAIL)' "$FSD/tfw.log"
    [ "$fw_rc" -eq 0 ] || FAIL=1
else
    echo "FAIL: test_fides_wrap.cpp did not build"; grep -v 'pragma message\|gsl-lite\|^ *|\|^ *[0-9]* |' \
        "$FSD/build_fw.log" | head -20 | sed 's/^/      /'; FAIL=1
fi
rm -rf "$FSD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1fc. FIDESC SEARCH  (callfidesc_ and its callback on the vendored"
echo "      fidesc: the codes, the count, the cost first, the best point)"
echo "==================================================================="
# callfidesc_ and its callback (the fidesc adapter region of localsolvers.c),
# extracted VERBATIM with the FIDES_* codes, the gn_shared region and the two
# helpers they call, and linked against the vendored fidesc (src/fidesc,
# compiled here with block 1fl's FL_FLAGS: the flag set the Makefile gives
# src/fidesc -- gnu-seq's CFLAGS and CPARALLEL, -DCORE and the fidesc
# target-specific '-O3 -DFX_BLAS_LINKED -I$(FIDESC_DIR)' --, with 1fl's grep that
# fails the block when the Makefile stops giving those), the real nist_bench.c and
# the four NIST objects block 5 builds (test_fidesc_cb.c). Every row of the
# adapter's error table (the codes callfidesc_ documents), the callback's answers, the monitor, the exit code, the log-space
# chain rule, and whole runs -- Rosenbrock, the decay model of block 1fs and the
# 27 NIST problems from both start points, BFGS and Gauss-Newton -- in which the
# cost-first callback and a full-evaluation one take the same iterates bit for
# bit and callfidesc_ returns the same point. Same environment as block 5: gcc
# compiles the test and mpicxx builds the NIST objects.
( FAIL=0
module purge >/dev/null 2>&1
module load cesga/2020 gcc openmpi/4.0.5_ft3 >/dev/null 2>&1
export OPENBLAS_NUM_THREADS=1
for _tool in gcc mpicxx; do
    if ! command -v "$_tool" >/dev/null 2>&1; then
        echo "FAIL: $_tool is not on PATH after 'module load cesga/2020 gcc openmpi/4.0.5_ft3'"
        exit 1
    fi
done
FCD=$(mktemp -d)
FC_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../lib/gsl-1.14/include -I../benchmarks/nist -I../benchmarks/nist/include"
FX_INC=$(find ../src/fidesc -name '*.h' -exec dirname {} \; | LC_ALL=C sort -u | sed 's/^/-I/' | tr '\n' ' ')
# The same flag line as block 1fl's FL_FLAGS (keep the two equal), checked
# against the Makefile by the same grep below.
FC_FX_FLAGS="-no-pie -std=gnu11 -cpp -DGNU -fcommon -DH5_USE_18_API -DCORE -fopenmp -O3 -DFX_BLAS_LINKED -I../src/fidesc"
FC_NIST="../benchmarks/nist/src/nist.o ../benchmarks/nist/src/nist_models.o ../benchmarks/nist/src/nist_jacobian.o ../benchmarks/nist/src/nist_capi.o"
{ grep -E '^#define FIDES_(NO_EVALUABLE|BUDGET) ' ../src/method_module/localsolvers.c
  awk '/^\/\* --- BEGIN gn_shared /,/^\/\* --- END gn_shared --- \*\//' ../src/method_module/localsolvers.c
  awk '/^\/\* --- BEGIN fidesc adapter /,/^\/\* --- END fidesc adapter --- \*\//' ../src/method_module/localsolvers.c
} > "$FCD/fidesc_block.inc"
: > "$FCD/ls_helpers.inc"
for sig in "static void ls_bound_check(" "static void ls_check_residual_convention("; do
    awk -v s="$sig" 'index($0, s) == 1 { p = 1 } p { print } p && $0 == "}" { p = 0 }' \
        ../src/method_module/localsolvers.c >> "$FCD/ls_helpers.inc"
done
if awk '/^static int fidesc_monitor\(/ { p = 1; seen = 1 } p && /ls_budget_/ { bad = 1 } p && /^\}/ { p = 0 }
        END { exit !(seen && !bad) }' ../src/method_module/localsolvers.c; then
    echo "ok  : fidesc_monitor asks no ls_budget_ function (the guard counts every call it is asked)"
else
    echo "FAIL: fidesc_monitor is missing or calls an ls_budget_ function"; FAIL=1
fi
if [ "$(grep -c '^#define FIDES_' "$FCD/fidesc_block.inc")" -ne 2 ] || \
   [ "$(grep -c '^static int ls_gn_hessian_assemble(' "$FCD/fidesc_block.inc")" -ne 1 ] || \
   [ "$(grep -c '^void callfidesc_(' "$FCD/fidesc_block.inc")" -ne 1 ] || \
   [ "$(grep -c '^static int fidesc_cb(' "$FCD/fidesc_block.inc")" -ne 1 ] || \
   [ "$(grep -c '^}' "$FCD/ls_helpers.inc")" -ne 2 ]; then
    echo "FAIL: the FIDES_* codes, the gn_shared or fidesc adapter region, or ls_bound_check/ls_check_residual_convention not found in localsolvers.c"; FAIL=1
elif [ -z "$FX_INC" ]; then
    echo "FAIL: src/fidesc holds no header: the vendored fidesc is missing"; FAIL=1
elif ! grep -qF -- '-O3 -DFX_BLAS_LINKED -I$(FIDESC_DIR)' ../Makefile; then
    echo "FAIL: the Makefile does not give src/fidesc '-O3 -DFX_BLAS_LINKED -I\$(FIDESC_DIR)': FC_FX_FLAGS here repeats it"; FAIL=1
elif ! ( cd .. && make benchmarks/nist/src/nist.o benchmarks/nist/src/nist_models.o \
                     benchmarks/nist/src/nist_jacobian.o benchmarks/nist/src/nist_capi.o \
       ) > "$FCD/objects.log" 2>&1; then
    echo "FAIL: the NIST objects did not build"; sed 's/^/      /' "$FCD/objects.log"; FAIL=1
else
    mkdir -p "$FCD/fx"
    fx_ok=1
    for c in $(find ../src/fidesc -name '*.c' | LC_ALL=C sort); do
        gcc $FC_FX_FLAGS -c -o "$FCD/fx/$(basename "${c%.c}").o" "$c" \
            >> "$FCD/fx.log" 2>&1 || fx_ok=0
    done
    if [ "$fx_ok" -ne 1 ]; then
        echo "FAIL: the vendored fidesc did not build"; head -20 "$FCD/fx.log" | sed 's/^/      /'; FAIL=1
    elif gcc -O0 -fopenmp -I"$FCD" -o "$FCD/test_fidesc_cb" test_fidesc_cb.c ../src/method_module/evaluationinterface.c \
           ../src/method_module/ls_budget.c ../src/method_module/sampling_space.c ../src/output/anytime.c \
           ../src/method_module/ls_gn.c ../benchmarks/nist/nist_bench.c $FC_NIST "$FCD"/fx/*.o \
           $FC_INC $FX_INC -lopenblas -lstdc++ -lm 2> "$FCD/build.log"; then
        "$FCD/test_fidesc_cb" || FAIL=1
    else
        echo "FAIL: test_fidesc_cb.c did not build"; head -20 "$FCD/build.log" | sed 's/^/      /'; FAIL=1
    fi
fi
rm -rf "$FCD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1fv. VENDORED fidesc  (src/fidesc is the copy, the Makefile compiles it"
echo "      with zero FMA, the binary exports one fides_minimize)"
echo "==================================================================="
# fidesc, the C11 translation of fides 0.8.2, is compiled into CORE from the copy
# tools/vendor_fidesc.sh made in src/fidesc (src/fidesc/VENDORED.md names the
# fidesc commit). Nothing a run prints would show any of the three things
# checked here.
#   A. The copy is the copy: src/fidesc holds exactly the script's list,
#      VENDORED.md names the fidesc commit, and every file -- and
#      validation/fidesc_linked_ref.json -- has the md5 it was copied with, so
#      nothing was edited by hand. Two negative cases give the check its teeth:
#      a scratch copy with one file edited, and one with a file missing, are
#      refused. And the Makefile's FIDESC_SRC is the script's list of .c files
#      (CMakeLists.txt's list is held to the Makefile's by
#      validation/cmake_source_parity.sh).
#   B. The flags: every fidesc source is compiled, into a scratch directory, with
#      the line the Makefile itself prints for its object (make -n -B), for both
#      GNU toolchains. -O3 -DFX_BLAS_LINKED is on each of those lines and on no
#      other object's, -fvisibility=hidden on brentq's; no compiler diagnostic;
#      zero fused multiply-add instructions in the objects (the GNU toolchains
#      compile for -march=x86-64, which has none, and -std=gnu11 would let any
#      later -march contract a*b+c); brentq hidden, every other global symbol
#      fx_* or fides_*, and fides_minimize defined once, by optimizer.o.
#   C. The binary exports exactly one fides_minimize -- fidesc's: the fides-cpp
#      wrapper's functions are fidescpp_minimize and fidescpp_status_str, and its
#      sources declare nothing by the old names --, both fidescpp_ functions,
#      fidesc's fx_ functions, no fides_status_str and no brentq. The binary is
#      $HPCOPT_BIN, else bin/paralleltestbed_CORE, else
#      bin/paralleltestbed_CORE_gnu-seq; C SKIPs when there is none.
# From the repository root: the Makefile's compile lines carry the embedded
# HDF5 archive by a relative path, and gcc refuses a missing input file even
# with -c. TCSTAMP=/dev/null lets make print either toolchain's lines whatever
# the .toolchain stamp of the tree says; -n runs nothing. LC_ALL=C: the sorted
# lists compared here and gcc's message text (the "linker input file unused"
# filter of B) must not depend on the caller's locale.
( FAIL=0; load_binary_env || exit 1
export OPENBLAS_NUM_THREADS=1
export LC_ALL=C
cd .. || exit 1
FVD=$(mktemp -d)
bash tools/vendor_fidesc.sh --check || FAIL=1
mkdir -p "$FVD/neg/src" "$FVD/neg/validation"
cp -r src/fidesc "$FVD/neg/src/" 2>/dev/null
cp validation/fidesc_linked_ref.json "$FVD/neg/validation/" 2>/dev/null
echo '/* edited by hand */' >> "$FVD/neg/src/fidesc/loop.c"
if VENDOR_FIDESC_ROOT="$FVD/neg" bash tools/vendor_fidesc.sh --check > "$FVD/neg1.log" 2>&1; then
    echo "FAIL: A. --check accepted a copy with loop.c edited by hand"; FAIL=1
elif grep -q '^      loop\.c: FAILED$' "$FVD/neg1.log"; then
    echo "ok  : A. negative case: a copy with loop.c edited by hand is refused (loop.c: FAILED)"
else
    echo "FAIL: A. --check refused the edited copy without naming loop.c:"
    sed 's/^/      /' "$FVD/neg1.log"; FAIL=1
fi
cp src/fidesc/loop.c "$FVD/neg/src/fidesc/loop.c" 2>/dev/null
mv "$FVD/neg/src/fidesc/roots.c" "$FVD/roots.c" 2>/dev/null
if VENDOR_FIDESC_ROOT="$FVD/neg" bash tools/vendor_fidesc.sh --check > "$FVD/neg2.log" 2>&1; then
    echo "FAIL: A. --check accepted a copy without roots.c"; FAIL=1
elif grep -q '^      < roots\.c$' "$FVD/neg2.log"; then
    echo "ok  : A. negative case: a copy without roots.c is refused (< roots.c)"
else
    echo "FAIL: A. --check refused the copy without roots.c without naming it:"
    sed 's/^/      /' "$FVD/neg2.log"; FAIL=1
fi
FV_C=$(bash tools/vendor_fidesc.sh --list | grep '\.c$')
FV_N=$(echo "$FV_C" | grep -c .)
FV_MK=$(make -n __fv_dump BENCH=CORE TCSTAMP=/dev/null --eval='__fv_dump:;@echo $(FIDESC_SRC)' 2>/dev/null \
        | tr ' ' '\n' | grep '\.c$' | sed 's|^\./src/fidesc/||' | sort)
if [ -n "$FV_MK" ] && [ "$FV_MK" = "$FV_C" ]; then
    echo "ok  : A. the Makefile's FIDESC_SRC is the script's list ($FV_N .c files)"
else
    echo "FAIL: A. the Makefile's FIDESC_SRC is not tools/vendor_fidesc.sh --list (< script, > Makefile):"
    diff <(echo "$FV_C") <(echo "$FV_MK") | grep '^[<>]' | sed 's/^/      /'; FAIL=1
fi
# B. fv_line <toolchain> <object>: the compile line the Makefile prints for it.
fv_line() {
    make -n -B BENCH=CORE TOOLCHAIN="$1" TCSTAMP=/dev/null "./$2" 2>/dev/null \
        | grep -F -- " -c ${2%.o}.c -o $2 "
}
for tc in gnu-mpi gnu-seq; do
    mkdir -p "$FVD/$tc"
    for c in $FV_C; do
        o=src/fidesc/${c%.c}.o
        cmd=$(fv_line "$tc" "$o")
        case "$cmd" in
            *" -O3 -DFX_BLAS_LINKED -I./src/fidesc"*) ;;
            *) echo "FAIL: B. $tc: the Makefile's line for $o lacks -O3 -DFX_BLAS_LINKED -I./src/fidesc: ${cmd:-no line}"
               FAIL=1; continue ;;
        esac
        if [ "$c" = brentq.c ]; then
            case "$cmd" in
                *" -fvisibility=hidden"*) ;;
                *) echo "FAIL: B. $tc: the Makefile's line for $o lacks -fvisibility=hidden"; FAIL=1 ;;
            esac
        fi
        cmd=${cmd/ -o $o / -o $FVD/$tc/${c%.c}.o }
        if ! eval "$cmd" 2> "$FVD/$tc/${c%.c}.err"; then
            echo "FAIL: B. $tc: src/fidesc/$c did not compile:"
            head -10 "$FVD/$tc/${c%.c}.err" | sed 's/^/      /'; FAIL=1
        elif grep -v 'linker input file unused because linking not done' "$FVD/$tc/${c%.c}.err" | grep -q .; then
            echo "FAIL: B. $tc: src/fidesc/$c compiled with diagnostics:"
            grep -v 'linker input file unused' "$FVD/$tc/${c%.c}.err" | head -10 | sed 's/^/      /'; FAIL=1
        fi
    done
    nobj=$(ls "$FVD/$tc"/*.o 2>/dev/null | wc -l)
    if [ "$nobj" -ne "$FV_N" ]; then
        echo "FAIL: B. $tc: $nobj fidesc objects compiled, $FV_N expected"; FAIL=1; continue
    fi
    # The pipe-and-sentinel form of fidesc's own fpcheck: a count of 0 is evidence
    # only if objdump ran and all of its text was read.
    if ! nfma=$( { objdump -d "$FVD/$tc"/*.o; echo "fv-end $?"; } | \
                 awk '/vfmadd|vfmsub|vfnmadd|vfnmsub/ { n++ } /./ { t++ } { l = $0 }
                      END { if (l != "fv-end 0" || t < 2) exit 1; print n + 0 }'); then
        echo "FAIL: B. $tc: objdump -d failed or printed nothing"; FAIL=1
    elif [ "$nfma" = 0 ]; then
        echo "ok  : B. $tc: $nobj fidesc objects from the Makefile's own lines (-O3 -DFX_BLAS_LINKED), no diagnostic, 0 fused multiply-add instructions"
    else
        echo "FAIL: B. $tc: $nfma fused multiply-add instructions in the fidesc objects:"
        objdump -d "$FVD/$tc"/*.o | grep -E 'vfmadd|vfmsub|vfnmadd|vfnmsub' | head -5 | sed 's/^/      /'; FAIL=1
    fi
    vis=$(readelf -sW "$FVD/$tc/brentq.o" | awk '$8 == "brentq" { print $5, $6 }')
    other=$(nm -g --defined-only "$FVD/$tc"/*.o | \
            awk 'NF == 3 && $3 !~ /^(fx_|fides_)/ && $3 != "brentq" { print $3 }' | sort -u | tr '\n' ' ')
    defs=$(nm -A -g --defined-only "$FVD/$tc"/*.o | \
           awk '$NF == "fides_minimize" { sub(/:.*/, "", $1); n = split($1, p, "/"); print p[n] }')
    if [ "$vis" = "GLOBAL HIDDEN" ] && [ -z "$other" ] && [ "$defs" = "optimizer.o" ]; then
        echo "ok  : B. $tc: brentq is GLOBAL HIDDEN, every other global is fx_*/fides_*, fides_minimize is defined once, by optimizer.o"
    else
        echo "FAIL: B. $tc: brentq '${vis:-absent}' (GLOBAL HIDDEN expected), other globals '${other}' (none expected), fides_minimize defined by '${defs}' (optimizer.o expected)"
        FAIL=1
    fi
done
cmd=$(fv_line gnu-mpi src/method_module/ls_gn.o)
case "$cmd" in
    "") echo "FAIL: B. the Makefile prints no line for src/method_module/ls_gn.o"; FAIL=1 ;;
    *"-O3"*|*"FX_BLAS_LINKED"*|*"fvisibility"*)
        echo "FAIL: B. fidesc's flags reach src/method_module/ls_gn.o: $cmd"; FAIL=1 ;;
    *)  echo "ok  : B. fidesc's flags stay on the fidesc objects (src/method_module/ls_gn.o has none of them)" ;;
esac
# C
FVBIN=${HPCOPT_BIN:-}
if [ -z "$FVBIN" ]; then
    for _c in ./bin/paralleltestbed_CORE ./bin/paralleltestbed_CORE_gnu-seq; do
        if [ -x "$_c" ]; then FVBIN=$_c; break; fi
    done
fi
if [ -z "$FVBIN" ] || [ ! -x "$FVBIN" ]; then
    echo "SKIP: C. no CORE binary (build bin/paralleltestbed_CORE or TOOLCHAIN=gnu-seq, or give HPCOPT_BIN)"
else
    nm -D --defined-only "$FVBIN" > "$FVD/dyn.txt" 2>/dev/null
    fv_dyn() { awk -v s="$1" '$3 == s' "$FVD/dyn.txt" | wc -l; }
    n_fm=$(fv_dyn fides_minimize); n_fs=$(fv_dyn fides_status_str); n_bq=$(fv_dyn brentq)
    n_cm=$(fv_dyn fidescpp_minimize); n_cs=$(fv_dyn fidescpp_status_str)
    n_fx=$(awk '$3 ~ /^fx_/' "$FVD/dyn.txt" | wc -l)
    n_src=$(cat src/method_module/fides_wrap.cpp include/method_module/fides_wrap.hpp | \
            grep -cE '(^|[^a-z_])fides_(minimize|status_str)[[:space:]]*\(')
    if [ "$n_fm" -eq 1 ] && [ "$n_fs" -eq 0 ] && [ "$n_bq" -eq 0 ] && [ "$n_cm" -eq 1 ] && \
       [ "$n_cs" -eq 1 ] && [ "$n_fx" -gt 0 ] && [ "$n_src" -eq 0 ]; then
        echo "ok  : C. $FVBIN (md5 $(md5sum < "$FVBIN" | cut -c1-8)): one fides_minimize (fidesc's), fidescpp_minimize and fidescpp_status_str, $n_fx fx_ functions, no fides_status_str, no brentq"
    else
        echo "FAIL: C. $FVBIN exports fides_minimize x$n_fm (1 expected), fides_status_str x$n_fs (0), brentq x$n_bq (0),"
        echo "      fidescpp_minimize x$n_cm (1), fidescpp_status_str x$n_cs (1), fx_ functions x$n_fx (>0);"
        echo "      declarations of the old names in the fides-cpp wrapper's sources: $n_src (0)"
        FAIL=1
    fi
fi
rm -rf "$FVD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1fl. fidesc ON THE SYSTEM OpenBLAS  (the vendored fidesc, linked"
echo "      backend, on fidesc's reference problems: final f and x in tolerance)"
echo "==================================================================="
# fidesc is bit-exact against Python fides only in its own build, which dlopens
# numpy's and scipy's OpenBLAS copies. Here it is compiled the way the Makefile
# compiles src/fidesc/ into CORE -- lib's GNU flags plus -O3 -DFX_BLAS_LINKED
# -Isrc/fidesc -- and linked to the system OpenBLAS 0.3.12 CORE links, and it
# runs fidesc's reference problems (Rosenbrock and NIST models, Fletcher if named, the
# fixtures of fidesc's linked-check, copied into fidesc_linked_ref.json by
# tools/vendor_fidesc.sh). The final f and x must agree with the bit-exact
# build's within the fixture's tolerance: |df| <= 1e-8 max(1,|f|) and
# max|dx| <= 1e-4 max(1,max|x|) (test_fidesc_linked.c, problems rebuilt in C,
# NIST through benchmarks/nist's C seam). The driver also checks that the
# backend it ran on answers "linked". Then the negative control: the same
# fixtures with every f moved by 1e-6 max(1,|f|) must fail on every problem, so
# a driver that compared nothing could not be green. OPENBLAS_NUM_THREADS=1:
# dsyevr, dgesdd and dgelsd change bits with the thread count.
( FAIL=0; load_gate_env || exit 1
export OPENBLAS_NUM_THREADS=1
FLD=$(mktemp -d)
FL_REF=fidesc_linked_ref.json
FL_NIST=../benchmarks/nist
# The Makefile's flags for src/fidesc (gnu-seq's CFLAGS and CPARALLEL, -DCORE,
# and the fidesc target-specific flags); the grep below fails the block when the
# Makefile stops giving src/fidesc the flags this line repeats. Block 1fc
# compiles src/fidesc with the same line (FC_FX_FLAGS): keep the two equal.
FL_FLAGS="-no-pie -std=gnu11 -cpp -DGNU -fcommon -DH5_USE_18_API -DCORE -fopenmp -O3 -DFX_BLAS_LINKED -I../src/fidesc"
FL_SRC=$(ls ../src/fidesc/*.c 2>/dev/null)
if ! grep -qF -- '-O3 -DFX_BLAS_LINKED -I$(FIDESC_DIR)' ../Makefile; then
    echo "FAIL: the Makefile does not give src/fidesc '-O3 -DFX_BLAS_LINKED -I\$(FIDESC_DIR)': FL_FLAGS here repeats it"; FAIL=1
elif [ -z "$FL_SRC" ] || [ ! -f "$FL_REF" ]; then
    echo "FAIL: no vendored fidesc (../src/fidesc/*.c) or no validation/$FL_REF (tools/vendor_fidesc.sh writes both)"; FAIL=1
else
    fl_ok=1
    for c in $FL_SRC; do
        gcc $FL_FLAGS -c "$c" -o "$FLD/fx_$(basename "${c%.c}").o" >> "$FLD/build.log" 2>&1 || fl_ok=0
    done
    for c in nist nist_models nist_jacobian nist_capi; do
        g++ -std=c++17 -O2 -fPIC -ffp-contract=off -I$FL_NIST/include -I$FL_NIST/src \
            -c $FL_NIST/src/$c.cpp -o "$FLD/nist_$c.o" >> "$FLD/build.log" 2>&1 || fl_ok=0
    done
    if [ "$fl_ok" = 1 ] && gcc $FL_FLAGS -I$FL_NIST/include -o "$FLD/test_fidesc_linked" test_fidesc_linked.c \
           "$FLD"/fx_*.o "$FLD"/nist_*.o -lopenblas -lstdc++ -lm -ldl >> "$FLD/build.log" 2>&1; then
        fl_ob=$(ldd "$FLD/test_fidesc_linked" | awk '/libopenblas/ { print $3 }')
        echo "OpenBLAS: ${fl_ob:-none} -> $(readlink -f "${fl_ob:-/dev/null}")"
        if python3 fidesc_linked_ref.py "$FL_REF" > "$FLD/ref.txt"; then
            "$FLD/test_fidesc_linked" < "$FLD/ref.txt" || FAIL=1
            fl_np=$(sed -n 's/^PROBLEMS //p' "$FLD/ref.txt")
            python3 fidesc_linked_ref.py "$FL_REF" --perturb-f 1e-6 > "$FLD/ref_bad.txt"
            fl_out=$("$FLD/test_fidesc_linked" < "$FLD/ref_bad.txt"); fl_rc=$?
            fl_nf=$(printf '%s\n' "$fl_out" | grep -c '^FAIL: [^ ]* \(FG\|FGH\|RES\) hu=')
            if [ "$fl_rc" -ne 0 ] && [ "$fl_nf" -eq "$fl_np" ]; then
                echo "ok  : negative control: every f moved by 1e-6 max(1,|f|), and all $fl_np problems fail"
            else
                echo "FAIL: negative control: rc $fl_rc, $fl_nf of $fl_np problems fail with every reference f moved by 1e-6 max(1,|f|)"; FAIL=1
            fi
        else
            echo "FAIL: fidesc_linked_ref.py refused validation/$FL_REF"; FAIL=1
        fi
    else
        echo "FAIL: the vendored fidesc or test_fidesc_linked.c did not build"; head -20 "$FLD/build.log" | sed 's/^/      /'; FAIL=1
    fi
fi
rm -rf "$FLD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1nl. NL2SOL AND A POINT THAT CANNOT BE EVALUATED  (calcr_/calcj_: a"
echo "      failed residual vector or Jacobian is NF = 0, never a value)"
echo "==================================================================="
# NL2SOL evaluates through calcr_ and calcj_ by reverse communication, and its
# contract for "R, or J, cannot be computed at X" is NF = 0, which dn2gb.f and
# dn2fb.f turn into IV(TOOBIG): a shorter step from the last accepted point.
# AMIGO's failed integration hands back DBL_MAX residuals, and passed on as a
# value they made every later iterate NaN (measurement V, 2026-10-21: B4, eSS +
# nl2sol.dn2gb, ERROR[60] on x[0] = -nan with HPCOPT_CHECK_BOX=1). Both functions
# are extracted VERBATIM from localsolvers.c, as block 1g extracts
# fides_final_status, and driven with an evaluable and a failed residual vector
# and Jacobian (test_nl2sol_nf.c); what they call is linked as shipped. And the
# best points calcr_ keeps: by ||R||^2, as it always was (returned when the
# budget cuts a search), and by the cost, returned where the convention is found
# broken (ls_gn.c; PEtab_PL_v4_0_0); and the convention sampled at nl2sol's own
# evaluations where the residual-mode value is the cost (HALF_SSQ, NORM).
( FAIL=0; load_gate_env || exit 1
NLD=$(mktemp -d)
NL_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../lib/gsl-1.14/include"
awk '/^int calcr_\(/,/^}/' ../src/method_module/localsolvers.c  > "$NLD"/calcr_calcj.inc
awk '/^int calcj_\(/,/^}/' ../src/method_module/localsolvers.c >> "$NLD"/calcr_calcj.inc
if [ "$(grep -c '^}' "$NLD"/calcr_calcj.inc)" -ne 2 ]; then
    echo "FAIL: calcr_ and calcj_ not both found in localsolvers.c"; FAIL=1
elif gcc -O0 -I"$NLD" -o "$NLD/test_nl2sol_nf" test_nl2sol_nf.c ../src/method_module/evaluationinterface.c \
       ../src/method_module/ls_budget.c ../src/method_module/sampling_space.c ../src/output/anytime.c \
       ../src/method_module/ls_gn.c $NL_INC -lm 2> "$NLD/build.log"; then
    "$NLD/test_nl2sol_nf" || FAIL=1
else
    echo "FAIL: test_nl2sol_nf.c did not build"; head -20 "$NLD/build.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$NLD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1ng. NLopt GRADIENT SOLVERS  (nlopt.LBFGS / nlopt.VAR1: callnlopt_ and"
echo "      fitnessfunction_nlopt against the vendored NLopt)"
echo "==================================================================="
# nlopt.LBFGS and nlopt.VAR1 run through callnlopt_ and fitnessfunction_nlopt,
# both extracted VERBATIM from localsolvers.c, as block 1nl extracts calcr_ and
# calcj_, with the statics ls_bound_check and nlopt_box_unscale they call and the
# path callnlopt_ hands the derivative-free three to (the ls_box and nlopt_dfo
# blocks, with hpcopt_seed_for and c-cmaes' boundary transformation: block 1nd
# drives it), and driven by scripted
# objectives against the vendored NLopt (test_nlopt_wrap.c); what they call --
# E and the box check, the budget guard, the sampling space, the anytime record
# -- is linked as shipped. The log variant: the objective gets E(y) and NLopt
# d f(E(y))/dy (held to a central difference in y), and LBFGS and VAR1 reach the
# natural optimum on the method's box with every point in [lb, ub]; the natural
# variant passes x and the gradient through bit for bit; and NIST lanczos1's
# model on exact data, from start1, ends below a sum of squares of 1e-12 (no
# absolute f tolerance stops it near 1e-7); and the guard before every
# evaluation holds the evaluation cap and <maxtime> through a line search whose
# every trial is rejected (no refused callback counted as an evaluation); and
# small parameters next to a large one converge (the x test in each range's units);
# and NIST misra1a reaches its certified sum of squares from both start points
# (the search in the box's units, nlopt_box_unscale); and a NaN iterate is not
# evaluated, and a cost or gradient that is not finite makes the point not
# evaluable with a zero gradient.
( FAIL=0; load_gate_env || exit 1
NGD=$(mktemp -d)
NG_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../lib/gsl-1.14/include -I../lib/nlopt/include -I../src/method_module_fortran/eSS/localsolvers/c-cmaes/src"
NG_LIB=$(cd ../lib/nlopt/lib64 && pwd)
NG_LS=../src/method_module/localsolvers.c
# In the order localsolvers.c defines them: callnlopt_ hands ids 0-2 to
# callnlopt_dfo before the code of the two gradient solvers, so a callnlopt_
# without the nlopt_dfo block (and the ls_box block and hpcopt_seed_for it uses)
# does not link.
awk '/^long hpcopt_seed_for/,/^}/' ../src/method_module/common_solver_operations.c > "$NGD"/nlopt_wrap.inc
awk -v s="static void ls_bound_check(" 'index($0, s) == 1 { p = 1 } p { print } p && $0 == "}" { p = 0 }' \
    $NG_LS >> "$NGD"/nlopt_wrap.inc
awk '/BEGIN ls_box/,/END ls_box/' $NG_LS >> "$NGD"/nlopt_wrap.inc
awk '/BEGIN nlopt_dfo/,/END nlopt_dfo/' $NG_LS >> "$NGD"/nlopt_wrap.inc
for sig in "static void nlopt_box_unscale(" "void callnlopt_(" "double fitnessfunction_nlopt("; do
    awk -v s="$sig" 'index($0, s) == 1 { p = 1 } p { print } p && $0 == "}" { p = 0 }' \
        $NG_LS >> "$NGD"/nlopt_wrap.inc
done
NG_MISSING=$(for sig in "long hpcopt_seed_for" "static void ls_bound_check(" "static int ls_box_make(" \
                        "static void callnlopt_dfo(" "static void nlopt_box_unscale(" "void callnlopt_(" \
                        "double fitnessfunction_nlopt("; do
                 awk -v s="$sig" 'index($0, s) == 1 { n++ } END { if (n != 1) printf "[%s] ", s }' "$NGD"/nlopt_wrap.inc
             done)
if [ -n "$NG_MISSING" ]; then
    echo "FAIL: not extracted exactly once from localsolvers.c / common_solver_operations.c: $NG_MISSING"; FAIL=1
elif gcc -O0 -I"$NGD" -o "$NGD/test_nlopt_wrap" test_nlopt_wrap.c \
       ../src/method_module_fortran/eSS/localsolvers/c-cmaes/src/boundary_transformation.c \
       ../src/method_module/evaluationinterface.c \
       ../src/method_module/ls_budget.c ../src/method_module/sampling_space.c ../src/output/anytime.c \
       $NG_INC -L"$NG_LIB" -lnlopt -Wl,-rpath,"$NG_LIB" -lm -lpthread 2> "$NGD/build.log"; then
    "$NGD/test_nlopt_wrap" || FAIL=1
else
    echo "FAIL: test_nlopt_wrap.c did not build"; head -20 "$NGD/build.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$NGD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1mq. MISQP'S OWN I/O  (the library's diagnostics are dropped, not fatal)"
echo "==================================================================="
# lib/misqp/gnu/libmisqp.so (GCC 4.4.7, no source) cannot do Fortran I/O against
# this libgfortran: every I/O statement inside it ends the process with exit
# code 2 (internal note 2026-09-12-misqp), and its QP solver QL prints its error
# messages whatever iprint says -- one misqp search on NIST hahn1 ended the whole
# run that way. misqp_io_guard.c, which RUN_MISQP calls before MISQP, points the
# library's own GOT slots of the eight libgfortran I/O entry points at no-ops.
# test_misqp_io_guard.c calls QL with a working array too short, iprint 1: a
# child without the guard dies with exit 2 (the defect, on the shipped library),
# a child with it gets QL's failure code back, the dropped statement counted, the
# eight slots rewritten, one warning, and its own Fortran I/O still printing. And
# RUN_MISQP installs the guard before its first MISQP call.
( FAIL=0; load_gate_env || exit 1
MQD=$(mktemp -d)
MQ_LIB=$(cd ../lib/misqp/gnu && pwd)
if gfortran -c test_misqp_io_own.f90 -o "$MQD/own.o" 2> "$MQD/build.log" && \
   gcc -O0 -Wall -o "$MQD/test_misqp_io_guard" test_misqp_io_guard.c ../src/method_module/misqp_io_guard.c \
       "$MQD/own.o" -I../include/method_module -L"$MQ_LIB" -lmisqp -Wl,-rpath,"$MQ_LIB" -lgfortran -lpthread -ldl \
       2>> "$MQD/build.log"; then
    ( cd "$MQD" && ./test_misqp_io_guard ) || FAIL=1
else
    echo "FAIL: test_misqp_io_guard.c did not build"; head -20 "$MQD/build.log" | sed 's/^/      /'; FAIL=1
fi
if awk '/^SUBROUTINE RUN_MISQP/ { p = 1 }
        p && /^[ \t]*CALL misqpioguard\(\)/ { g = 1 }
        p && /^[ \t]*CALL MISQP\(/ { if (!g) bad = 1; c = 1 }
        /^END SUBROUTINE RUN_MISQP/ { p = 0 }
        END { exit !(g && c && !bad) }' ../src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90; then
    echo "ok  : RUN_MISQP installs the guard before its first MISQP call"
else
    echo "FAIL: RUN_MISQP does not CALL misqpioguard() before CALL MISQP"; FAIL=1
fi
rm -rf "$MQD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1zv. VARIABLES AT AND BELOW ZERO  (what the natural variant does with"
echo "      a point next to 0 or under it)"
echo "==================================================================="
# The natural variant (<log_search> 0) searches [lb, ub] itself, so a variable
# can sit at 0, next to it or below it, and some code there assumed it could
# not (negative-variable review, 2026-10-23):
#  * B6's Jacobian. b6_get_jacobian (ggn.c, in libAMIGObench.so) evaluates
#    through ggn(), which truncates the array it is handed IN PLACE to a grid
#    of 1e-5, and it was handed the caller's point: in the natural variant
#    NL2SOL's own iterate (calcj_), floored behind its back at every Jacobian.
#    amigo_dl_jacobian hands it a copy. test_b6_jacobian_alias.c compiles
#    benchmark_amigo_dl.c and ls_budget.c as the CORE binary does and drives
#    them on the library a run loads (HPCOPT_AMIGO_SO, else the in-tree link),
#    from the repository root (B6 reads its data through ./source).
#  * ssm_isdif2 (localsolver.f90), the test ssm_local_filters keeps a local
#    solution by: typesearch was set to "LT" once, before the loop over the
#    stored solutions, and turned to "GE" inside it, so from the second stored
#    solution on the relative test was absolute and 0 against 1e-20 was
#    different. test_ssm_isdif2.f90 drives the real one, extracted verbatim,
#    with the solution that matters as column 1 and as column 2.
#  * eSS's duplicate test (check_duplicated_replace): |a - b| / max(|a|, |b|)
#    < 1e-3 cannot pass next to a coordinate's 0 (+1e-9 against -1e-9 is 2);
#    the denominator is floored at 1e-3 of the method's box where the box holds
#    0 (XL <= 0 <= XU); a box away from 0 keeps the old test.
#    test_duplicate_floor.f90 runs the pair test cut verbatim out of it.
#  * nl2sol.dn2fb's difference step (dn2fb.f): sqrt(eps) max(|x|, 1/D) is set
#    by 1/D next to 0 and can outgrow a box like [0, 1e-7]; wider than the
#    room on both sides it was TOOBIG, IV(1) = 65, the end of the search. It is
#    half the box's width there now. test_dn2fb_tiny_box.c drives the library's
#    NL2SOL on a toy problem with one variable in a tiny box, against the base's
#    results computed here and now: a second NL2SOL whose dn2fb.f is the shipped
#    one without the two statements of the fix, same compiler, same flags.
#  * misqp's difference step (misqp_interface.f90, both gradient helpers):
#    1e-7 max(1e-5, |x|) is 1e-12 at x = 0; where the box holds 0 the scale is
#    floored at 1e-2 of the box's width. test_misqp_step_zero.f90 drives the real
#    helpers, extracted verbatim as block 1c extracts them.
( FAIL=0; load_gate_env || exit 1
ZVD=$(mktemp -d)
ZV_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized"
ZV_AMIGO=../benchmarks/systemsBiology/biopredynbench-main/source
ZV_BLAS=${HPCOPT_BLAS_LIB:-/opt/cesga/2020/gentoo/22072020/usr/lib64/libopenblas.so.0}
[ -e "$ZV_BLAS" ] || ZV_BLAS=-lopenblas
if ! have_component "libAMIGO kernel"; then
    skip_component "libAMIGO kernel" part || FAIL=1
elif gcc -O2 -o "$ZVD/test_b6_jacobian_alias" test_b6_jacobian_alias.c ../src/method_module/benchmark_amigo_dl.c \
       ../src/method_module/ls_budget.c $ZV_INC -no-pie -rdynamic -Wl,--whole-archive \
       $ZV_AMIGO/lib/hdf5-1.8.12/lib/libhdf5.a $ZV_AMIGO/lib/gsl-1.14/lib/libgsl.a \
       $ZV_AMIGO/lib/gsl-1.14/lib/libgslcblas.a -Wl,--no-whole-archive "$ZV_BLAS" -lz -lm -ldl -lpthread \
       2> "$ZVD/b6.log"; then
    ( cd .. && OPENBLAS_NUM_THREADS=1 timeout 300 "$ZVD/test_b6_jacobian_alias" \
          benchmarks/systemsBiology/biopredynbench-main/source/bin/libAMIGObench.so ) || FAIL=1
else
    echo "FAIL: test_b6_jacobian_alias.c did not build"; head -20 "$ZVD/b6.log" | sed 's/^/      /'; FAIL=1
fi
ZV_ESS=../src/method_module_fortran/eSS
cp $ZV_ESS/scattersearchtypes.f90 $ZV_ESS/common_functions.f90 test_misqp_stubs.c "$ZVD"/
cp test_ssm_isdif2.f90 "$ZVD"/
awk '(!p) && $0 ~ /^[ \t]*SUBROUTINE ssm_isdif2[ \t]*[(]/ { p = 1 }
     p { print }
     p && $0 ~ /^[ \t]*END SUBROUTINE ssm_isdif2[ \t]*$/ { p = 0 }' \
    $ZV_ESS/localsolvers/localsolver.f90 > "$ZVD/ssm_isdif2.inc"
if [ "$(grep -c 'END SUBROUTINE ssm_isdif2' "$ZVD/ssm_isdif2.inc")" -ne 1 ]; then
    echo "FAIL: ssm_isdif2 not found in localsolver.f90"; FAIL=1
elif ( cd "$ZVD" && gcc -c test_misqp_stubs.c && \
       gfortran -fcheck=bounds -std=legacy -cpp -o tid scattersearchtypes.f90 common_functions.f90 \
           test_ssm_isdif2.f90 test_misqp_stubs.o ) > "$ZVD/tid.log" 2>&1; then
    "$ZVD/tid" || FAIL=1
else
    echo "FAIL: test_ssm_isdif2.f90 did not build"; tail -20 "$ZVD/tid.log" | sed 's/^/      /'; FAIL=1
fi
cp test_duplicate_floor.f90 "$ZVD"/
awk 'index($0, "ALLOCATE(denom22(DIMEN(1),size(index1)))") { p = 1 }
     p { print }
     p && index($0, "CALL reajust_index(BBB)") { p = 0 }' \
    $ZV_ESS/scattersearchfunctions.f90 > "$ZVD/duplicate_pair_test.inc"
if [ "$(grep -c 'ALLOCATE(denom22' "$ZVD/duplicate_pair_test.inc")" -ne 1 ] || \
   [ "$(grep -c 'CALL reajust_index(BBB)' "$ZVD/duplicate_pair_test.inc")" -ne 1 ]; then
    echo "FAIL: the pair test of check_duplicated_replace not found in scattersearchfunctions.f90"; FAIL=1
elif ( cd "$ZVD" && gcc -c test_misqp_stubs.c && \
       gfortran -fcheck=bounds -std=legacy -cpp -o tdf scattersearchtypes.f90 common_functions.f90 \
           test_duplicate_floor.f90 test_misqp_stubs.o ) > "$ZVD/tdf.log" 2>&1; then
    "$ZVD/tdf" || FAIL=1
else
    echo "FAIL: test_duplicate_floor.f90 did not build"; tail -20 "$ZVD/tdf.log" | sed 's/^/      /'; FAIL=1
fi
# The library's NL2SOL, as its sub-Makefile lists it (SRC), with its flags.
ZV_NL=../src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol
ZV_NLS=$(awk '/^SRC/ { f = 1 } f { print } f && !/\\$/ { exit }' $ZV_NL/Makefile | \
         sed -e 's/^SRC *[+:]*= *//' -e 's/\\//g' | tr -s ' \t' '\n' | grep '\.f$')
mkdir -p "$ZVD/nl2sol" "$ZVD/nl2sol_base"
# The base's dn2fb.f: the shipped one without the fix's IF and its continuation line. A dn2fb.f without
# them (the base itself) is its own base. Either way the test checks that the base's lines show the defect
# (IV(1) = 65 where the step fits on neither side), so a reference that is not the unfixed code fails.
sed -e '/^         IF (XK - H \.LT\. B(1,K) \.AND\. XK + H \.GT\. B(2,K))$/{N;d;}' "$ZV_NL/dn2fb.f" \
    > "$ZVD/nl2sol_base/dn2fb.f"
ZV_CUT=$(( $(wc -l < "$ZV_NL/dn2fb.f") - $(wc -l < "$ZVD/nl2sol_base/dn2fb.f") ))
if [ "$(echo "$ZV_NLS" | grep -c -x 'dn2fb.f')" -ne 1 ]; then
    echo "FAIL: dn2fb.f is not in the SRC list of $ZV_NL/Makefile"; FAIL=1
elif { [ "$ZV_CUT" -ne 0 ] && [ "$ZV_CUT" -ne 2 ]; } || grep -q 'DMIN1(H' "$ZVD/nl2sol_base/dn2fb.f"; then
    echo "FAIL: the two statements of dn2fb.f's step clamp could not be taken out (no base to compare with)"; FAIL=1
elif ( set -e; for f in $ZV_NLS; do gfortran -O2 -cpp -DGNU -std=legacy -c "$ZV_NL/$f" -o "$ZVD/nl2sol/${f%.f}.o"; done
       ar rcs "$ZVD/libnl2sol_test.a" "$ZVD"/nl2sol/*.o
       for o in "$ZVD"/nl2sol/*.o; do [ "$(basename "$o")" = dn2fb.o ] || cp "$o" "$ZVD/nl2sol_base/"; done
       gfortran -O2 -cpp -DGNU -std=legacy -c "$ZVD/nl2sol_base/dn2fb.f" -o "$ZVD/nl2sol_base/dn2fb.o"
       ar rcs "$ZVD/libnl2sol_base.a" "$ZVD"/nl2sol_base/*.o
       gcc -O2 -o "$ZVD/tdfb" test_dn2fb_tiny_box.c -L"$ZVD" -lnl2sol_test -lgfortran -lm
       gcc -O2 -o "$ZVD/tdfb_base" test_dn2fb_tiny_box.c -L"$ZVD" -lnl2sol_base -lgfortran -lm
       "$ZVD/tdfb_base" --print > "$ZVD/tdfb_base.txt" ) > "$ZVD/tdfb.log" 2>&1; then
    [ "$ZV_CUT" -eq 0 ] && echo "      (dn2fb.f has no step clamp: it is its own base)"
    "$ZVD/tdfb" "$ZVD/tdfb_base.txt" || FAIL=1
else
    echo "FAIL: test_dn2fb_tiny_box.c and NL2SOL did not build"; tail -20 "$ZVD/tdfb.log" | sed 's/^/      /'; FAIL=1
fi
ZV_MQ=$ZV_ESS/localsolvers/misqp/misqp_interface.f90
cp test_misqp_step_zero.f90 "$ZVD"/
awk '/^SUBROUTINE evaluate_gradient /,/^END SUBROUTINE evaluate_gradient/' $ZV_MQ > "$ZVD/evaluate_gradient.inc"
awk '/^INTEGER FUNCTION misqp_fd_direction/,/^END FUNCTION misqp_fd_direction/' $ZV_MQ > "$ZVD/misqp_fd_direction.inc"
awk '/^SUBROUTINE evaluate_gradient_parallel /,/^END SUBROUTINE evaluate_gradient_parallel/' $ZV_MQ \
    > "$ZVD/evaluate_gradient_parallel.inc"
if [ "$(grep -c '^END SUBROUTINE evaluate_gradient$' "$ZVD/evaluate_gradient.inc")" -ne 1 ] || \
   [ "$(grep -c '^END FUNCTION misqp_fd_direction' "$ZVD/misqp_fd_direction.inc")" -ne 1 ] || \
   [ "$(grep -c '^END SUBROUTINE evaluate_gradient_parallel' "$ZVD/evaluate_gradient_parallel.inc")" -ne 1 ]; then
    echo "FAIL: evaluate_gradient / misqp_fd_direction / evaluate_gradient_parallel not found in misqp_interface.f90"
    FAIL=1
elif ( cd "$ZVD" && gcc -c test_misqp_stubs.c && \
       gfortran -std=legacy -cpp -fopenmp -DOPENMP -o tmsz scattersearchtypes.f90 common_functions.f90 \
           test_misqp_step_zero.f90 test_misqp_stubs.o ) > "$ZVD/tmsz.log" 2>&1; then
    OMP_NUM_THREADS=2 "$ZVD/tmsz" || FAIL=1
else
    echo "FAIL: test_misqp_step_zero.f90 did not build"; tail -20 "$ZVD/tmsz.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$ZVD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1h. GAUSS-NEWTON CONVENTION  (which function fides.gn thinks it minimises)"
echo "==================================================================="
# The scale of the Gauss-Newton Hessian is a property of the problem class, not
# something to be guessed from the first point the search happens to visit: on
# PEtab the ratio f/sum(r^2) reads 0.50 at a typical point and 1.27 near x=0,
# and the old classifier cached whichever it saw first for the whole process.
( FAIL=0; load_gate_env || exit 1
GNCD=$(mktemp -d)
if gcc -O0 -o "$GNCD"/test_gn_convention test_gn_convention.c \
       ../src/method_module/ls_gn.c -I../include -I../include/method_module -lm 2>/dev/null; then
    "$GNCD"/test_gn_convention || FAIL=1
else
    echo "FAIL: test_gn_convention.c did not build"; FAIL=1
fi
rm -rf "$GNCD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1i. fides.gn/fidesc.gn INPUT GUARD  (a class with no residuals is refused, not run;"
echo "     and the fidesc names reach their branch of localsolver.f90)"
echo "     [needs the CORE binary and mpirun; ~1 minute]"
echo "==================================================================="
# fides.gn builds a scaled J^T*J. A class that exposes no Jacobian has no such
# Hessian, and until the guard existed those runs were ACCEPTED: every fides.gn
# evaluation found no Jacobian, warned once, and returned the point as
# non-evaluable -- a local search that could not improve anything, for the whole
# campaign, with nothing in the log after the first warning. It is an input
# mistake and it has to be reported as one, at the input. fidesc.gn (fidesc, the
# C translation of fides 0.8.2, in Gauss-Newton mode) builds the same matrix and
# is held to the same rule. The last part runs fidesc and fidesc.gn for real: a
# name on the input's list with no branch in localsolver.f90 ends the run with
# STOP 13, which no parse-only case can see.
# ldd is run FROM THE REPO ROOT, like the cases themselves. The binary is linked
# against ./lib/misqp/gnu/libmisqp.so -- a DT_NEEDED entry with a slash in it, so
# the loader resolves it relative to the CURRENT DIRECTORY. From validation/ that
# one library always reads "not found" and every run would be skipped.
#
# The three cases below RUN the binary, with the binary's own environment
# loaded by the subshell below. Should the loader still fail to find
# libpython3.9, every case comes back rc=127 having executed nothing: that says
# nothing about the guard under test, so it is a SKIP with the reason, not a
# FAIL. Both halves are checked -- ldd up front, and rc=127 per case for a
# library that only fails to resolve at load time.
( FAIL=0; load_binary_env || exit 1
# fidesc's BLAS is the system OpenBLAS (an OpenMP build): one thread, so its
# results do not depend on the machine's core count.
export OPENBLAS_NUM_THREADS=1
# WHICH library fails to resolve decides the verdict, and the old condition did
# not look. libpython3.9 is the run environment's business: this block loads it
# itself now, and if it is still missing then the binary is fine and the
# machine is not -- a SKIP. Anything else (libmisqp.so, libnlopt, libamici,
# libmpi) is a broken or half-linked BUILD, and reporting that as a SKIP is how
# a binary that cannot run at all used to walk past this block in silence.
LDD_MISSING=
if [ -x ../bin/paralleltestbed_CORE ]; then
    LDD_MISSING=$( ( cd .. && ldd bin/paralleltestbed_CORE ) 2>/dev/null | grep "not found" )
fi
LDD_BROKEN=$(printf '%s\n' "$LDD_MISSING" | grep "not found" | grep -v "libpython3\.9")
if [ ! -x ../bin/paralleltestbed_CORE ]; then
    echo "SKIP: ../bin/paralleltestbed_CORE not built"
elif [ -n "$LDD_BROKEN" ]; then
    echo "FAIL: the CORE binary cannot resolve libraries that belong to the build, not"
    echo "      to the run environment. Rebuild it (make BENCH=CORE). Missing:"
    printf '%s\n' "$LDD_BROKEN" | sed 's/^/      /'
    FAIL=1
elif [ -n "$LDD_MISSING" ]; then
    echo "SKIP: the CORE binary cannot resolve the python 3.9.9 runtime, so it cannot be"
    echo "      run here even with the run environment loaded. Missing:"
    printf '%s\n' "$LDD_MISSING" | sed 's/^/      /'
else
    GND=$(mktemp -d)
    # The two cases differ ONLY in <typebench> and <solver>; everything else is
    # the same minimal saCeSS block, so nothing but the guard can explain a
    # different verdict.
    gn_xml() {   # $1 = typebench, $2 = local solver
        cat > "$GND/in_$3.xml" <<XMLEOF
<xml>
    <run>
        <typebench> $1 </typebench>
        <id> 1 </id>
        <log_scale> 0 </log_scale>
        <output> 0 </output>
        <verbose> 0 </verbose>
        <local_search> 1 </local_search>
        <stopping_criteria>
            <maxevaluation> 100 </maxevaluation>
            <maxtime> 1 </maxtime>
            <vtr> -1e30 </vtr>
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
            <solver> $2 </solver>
            <tol> 2 </tol>
            <evalmax> 100 </evalmax>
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
        <migration_max_time> 10 </migration_max_time>
    </parallelization>
    <problem>
        <dim> 2 </dim>
        <ineq> 0 </ineq>
        <neq> 0 </neq>
        <int_var> 0 </int_var>
        <bin_var> 0 </bin_var>
        <lb> -5d0,-5d0 </lb>
        <ub> 5d0,5d0 </ub>
    </problem>
</xml>
XMLEOF
    }
    # The accepted cases are run with ONE rank on purpose: the parse then
    # completes and the run stops at ERROR[39] (saCeSS needs more than one
    # processor), which is reached from solversinterface.c long after the
    # input module has had its say. Asserting 39 -- not merely "anything but
    # 47" -- is what makes those two cases evidence: the configuration was
    # read whole and the guard let it through.
    gn_case() {  # $1 = tag, $2 = expected rc, $3 = what
        ( cd .. && ./bin/paralleltestbed_CORE "$GND/in_$1.xml" "$GND/out_$1" ) \
            > "$GND/log_$1" 2>&1
        rc=$?
        if [ "$rc" -eq 127 ]; then
            echo "SKIP: $3 (rc=127: the binary could not be loaded -- missing shared library)"
            sed -n '1,3p' "$GND/log_$1" | sed 's/^/      /'
            return 0
        fi
        if [ "$2" -eq 47 ]; then
            if [ "$rc" -eq 47 ] && grep -q "ERROR\[47\]" "$GND/log_$1"; then
                echo "ok  : $3 (rc=$rc)"
            else
                echo "FAIL: $3 (rc=$rc, expected 47 with an ERROR[47] line)"
                sed -n '1,12p' "$GND/log_$1"; FAIL=1
            fi
        else
            if [ "$rc" -eq "$2" ] && ! grep -q "ERROR\[47\]" "$GND/log_$1"; then
                echo "ok  : $3 (rc=$rc, the parse ran to completion)"
            else
                echo "FAIL: $3 (rc=$rc, expected $2 and no ERROR[47])"
                sed -n '1,12p' "$GND/log_$1"; FAIL=1
            fi
        fi
    }
    # 1. The defect: a class with no residuals asking for fides.gn.
    gn_xml noiselessBBOB fides.gn bbobgn
    gn_case bbobgn 47 "noiselessBBOB + fides.gn is refused at the input"
    # 2. The guard must not swallow the classes that DO have residuals...
    #    (AMIGO needs libAMIGObench.so, which is built from the libAMIGO kernel:
    #    without it the run stops at the dlopen, rc 1, and says nothing about the
    #    guard.)
    gn_xml systemBiology_AMIGO fides.gn amigogn
    if have_component "libAMIGO kernel"; then
        gn_case amigogn 39 "systemBiology_AMIGO + fides.gn is accepted"
    else
        skip_component "libAMIGO kernel" part || FAIL=1
    fi
    # 3. ...nor the other fides, which needs only the gradient and is legal
    #    on any class.
    gn_xml noiselessBBOB fides bbobplain
    gn_case bbobplain 39 "noiselessBBOB + plain fides is accepted"
    # 4. fidesc.gn: the same refusal, naming fidesc.gn and pointing at its BFGS
    #    twin fidesc rather than at fides.
    gn_xml noiselessBBOB fidesc.gn bbobfcgn
    gn_case bbobfcgn 47 "noiselessBBOB + fidesc.gn is refused at the input"
    if grep -q "ERROR\[47\]" "$GND/log_bbobfcgn"; then
        if grep -q "<solver> says fidesc.gn but typebench is \"noiselessBBOB\", which exposes no residuals. Use 'fidesc':" \
                "$GND/log_bbobfcgn"; then
            echo "ok  : the refusal names fidesc.gn and points at fidesc"
        else
            echo "FAIL: the ERROR[47] cause line does not name fidesc.gn and point at 'fidesc':"
            sed -n '1,6p' "$GND/log_bbobfcgn" | sed 's/^/      /'; FAIL=1
        fi
    fi
    # 5. ...accepted where there are residuals...
    gn_xml systemBiology_AMIGO fidesc.gn amigofcgn
    if have_component "libAMIGO kernel"; then
        gn_case amigofcgn 39 "systemBiology_AMIGO + fidesc.gn is accepted"
    else
        skip_component "libAMIGO kernel" part || FAIL=1
    fi
    # 6. ...and plain fidesc, which needs only the gradient, on any class.
    gn_xml noiselessBBOB fidesc bbobfc
    gn_case bbobfc 39 "noiselessBBOB + plain fidesc is accepted"
    # 7. THE DISPATCH. One run per name on NIST chwirut1 (id 2: 3 parameters,
    #    residuals and an analytic Jacobian), the shipped input with <solver>
    #    replaced and a 600-evaluation budget: saCeSS on 2 ranks for an MPI build,
    #    ScatterSearch on one for a sequential one. Pass: rc 0, at least one line
    #    of callfidesc_ in the right mode, and no "local solver not dispatched"
    #    (the final else of call_local_solver, STOP 13).
    if ( cd .. && ldd bin/paralleltestbed_CORE 2>/dev/null ) | grep -q libmpi; then
        DSP_METHOD=saCeSS; DSP_LAUNCH="mpirun -np 2 --oversubscribe"
    else
        DSP_METHOD=ScatterSearch; DSP_LAUNCH=""
    fi
    if [ -n "$DSP_LAUNCH" ] && ! command -v mpirun >/dev/null 2>&1; then
        echo "SKIP: the dispatch of fidesc/fidesc.gn (mpirun is not on PATH)"
    else
        for dsp in "fidesc 0" "fidesc.gn 1"; do
            dsp_name=${dsp% *}; dsp_gn=${dsp#* }
            sed -e "s#<method name=\"saCeSS\">#<method name=\"$DSP_METHOD\">#" \
                -e "s#<solver> nl2sol.dn2gb </solver>#<solver> $dsp_name </solver>#" \
                -e 's#<maxevaluation> 20000 #<maxevaluation> 600 #' \
                -e 's#<maxtime> 60 #<maxtime> 20 #' \
                -e 's#<evalmax> 500 #<evalmax> 100 #' \
                -e 's#<hdf5_output> 1 #<hdf5_output> 0 #' \
                -e 's#<json_output> 1 #<json_output> 0 #' \
                ../inputs/nist/nist_02_chwirut1.xml > "$GND/dsp_$dsp_name.xml"
            if ! grep -q "<solver> $dsp_name </solver>" "$GND/dsp_$dsp_name.xml" || \
               ! grep -q "<maxevaluation> 600 " "$GND/dsp_$dsp_name.xml"; then
                echo "FAIL: inputs/nist/nist_02_chwirut1.xml no longer has the lines this case edits"
                FAIL=1; continue
            fi
            # < /dev/null: mpirun forwards stdin to rank 0 (as block 1ms says).
            ( cd .. && timeout 300 $DSP_LAUNCH ./bin/paralleltestbed_CORE "$GND/dsp_$dsp_name.xml" \
                  "$GND/dsp_out_$dsp_name" < /dev/null ) > "$GND/dsp_log_$dsp_name" 2>&1
            rc=$?
            nl=$(grep -c "fidesc gn=$dsp_gn exit=" "$GND/dsp_log_$dsp_name")
            if [ "$rc" -eq 0 ] && [ "$nl" -ge 1 ] && \
               ! grep -q "local solver not dispatched" "$GND/dsp_log_$dsp_name"; then
                echo "ok  : <solver> $dsp_name reaches callfidesc_ ($DSP_METHOD, rc=0, $nl line(s) 'fidesc gn=$dsp_gn exit=')"
            else
                echo "FAIL: <solver> $dsp_name: rc=$rc, $nl line(s) 'fidesc gn=$dsp_gn exit=' (expected rc 0 and at least one)"
                tail -12 "$GND/dsp_log_$dsp_name" | sed 's/^/      /'; FAIL=1
            fi
        done
    fi
    rm -rf "$GND"
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1j. CMA-ES INITIAL STEP  (which step a local search starts from)"
echo "==================================================================="
# callcmaes_ started every local search from sigma = range/4 -- pycma's
# recommendation for a GLOBAL search -- under a comment claiming a smaller
# sigma "to search locally". Task 2.13 made that rule selectable
# (HPCOPT_CMAES_SIGMA: range4, range10, local, or a bare fraction of the box)
# and measured the three on VEP P1 and BBOB; range4 stayed the default then
# (internal note 2026-09-13-cmaes-sigma). Since 2026-10-21 the default is local:
# with the search in box units and a budget of 10*dim, 67 % of the searches
# improve their start point against 23 % with range4
# (internal note 2026-10-21-cmaes-dfo). What this block owns is the mapping
# and the fallback: a misspelt env var must not be able to hand CMA-ES a step
# of zero. Extract the rule VERBATIM, as blocks 1f and 1g do, so a copy cannot
# stay green while the shipped one rots.
( FAIL=0; load_gate_env || exit 1
CSD=$(mktemp -d)
awk '/BEGIN cmaes_initial_sigma/,/END cmaes_initial_sigma/' \
    ../src/method_module/localsolvers.c > "$CSD"/cmaes_initial_sigma.inc
if [ "$(grep -c '^}' "$CSD"/cmaes_initial_sigma.inc)" -ne 2 ] || \
   [ "$(grep -c '^#define CMAES_SIGMA_' "$CSD"/cmaes_initial_sigma.inc)" -ne 4 ]; then
    echo "FAIL: the cmaes_initial_sigma block was not extracted whole from localsolvers.c"
    FAIL=1
elif gcc -O0 -Wall -o "$CSD"/test_cmaes_sigma test_cmaes_sigma.c -I"$CSD" -lm 2>/dev/null; then
    "$CSD"/test_cmaes_sigma || FAIL=1
else
    echo "FAIL: test_cmaes_sigma.c did not build"; FAIL=1
fi
rm -rf "$CSD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1k. CMA-ES SEED  (a <seed> reaches CMA-ES, per rank and per search)"
echo "==================================================================="
# callcmaes_ called cmaes_init with inseed = 0, which c-cmaes reads as "seed
# yourself from the clock" (cmaes.c:2792), so the XML <seed> never reached
# CMA-ES and no cmaes run was repeatable -- task 2.13 had to pool independent
# draws instead of pairing them. The seed now comes from hpcopt_seed_for, the
# derivation <seed> already uses for every other stream (63fdb90), with the
# restart index counting that rank's local searches. Extract it VERBATIM from
# common_solver_operations.c, as the blocks above do with their subjects.
( FAIL=0; load_gate_env || exit 1
KSD=$(mktemp -d)
awk '/^long hpcopt_seed_for/,/^}/' \
    ../src/method_module/common_solver_operations.c > "$KSD"/hpcopt_seed_for.inc
if [ ! -s "$KSD"/hpcopt_seed_for.inc ] || \
   [ "$(grep -c 'seed_user' "$KSD"/hpcopt_seed_for.inc)" -lt 1 ]; then
    echo "FAIL: hpcopt_seed_for was not extracted from common_solver_operations.c"
    echo "      (still static, or renamed -- callcmaes_ needs it non-static)"
    FAIL=1
elif gcc -O0 -Wall -o "$KSD"/test_cmaes_seed test_cmaes_seed.c -I"$KSD" -I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -lm 2>/dev/null; then
    "$KSD"/test_cmaes_seed || FAIL=1
else
    echo "FAIL: test_cmaes_seed.c did not build"; FAIL=1
fi
rm -rf "$KSD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1cm. CMA-ES AS A LOCAL SEARCH  (callcmaes_ on a scripted objective: a box"
echo "      across twelve orders of magnitude, a fixed coordinate, the budget)"
echo "==================================================================="
# callcmaes_ is extracted VERBATIM -- the CMA-ES section of localsolvers.c, from
# the cmaes_initial_sigma block to the end of callcmaes_, plus ls_bound_check --
# with hpcopt_seed_for, and linked with c-cmaes, the evaluation entry, the budget
# guard and the anytime record as shipped (test_cmaes_ls.c). On a box whose widths
# differ by orders of magnitude c-cmaes used to stop at generation 0 on its
# condition-number test (AMIGO B2, PLANG 3.0.0: one evaluation per local search).
# The test runs in a directory of its own: what the search leaves in the working
# directory is part of what it checks.
( FAIL=0; load_gate_env || exit 1
CMD=$(mktemp -d)
CM_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../lib/gsl-1.14/include -I../src/method_module_fortran/eSS/localsolvers/c-cmaes/src"
CMAES_SRC=../src/method_module_fortran/eSS/localsolvers/c-cmaes/src
awk '/BEGIN cmaes_initial_sigma/ { p = 1 } p { print } p && /^void callcmaes_\(/ { c = 1 } c && /^}/ { exit }' \
    ../src/method_module/localsolvers.c > "$CMD"/cmaes_section.inc
awk '/BEGIN ls_box/,/END ls_box/' ../src/method_module/localsolvers.c > "$CMD"/ls_box.inc
awk '/^static void ls_bound_check\(/,/^}/' ../src/method_module/localsolvers.c > "$CMD"/ls_bound_check.inc
awk '/^long hpcopt_seed_for/,/^}/' ../src/method_module/common_solver_operations.c > "$CMD"/hpcopt_seed_for.inc
if [ "$(grep -c '^void callcmaes_(' "$CMD"/cmaes_section.inc)" -ne 1 ] || [ "$(tail -1 "$CMD"/cmaes_section.inc)" != "}" ] || \
   [ ! -s "$CMD"/ls_bound_check.inc ] || [ ! -s "$CMD"/hpcopt_seed_for.inc ]; then
    echo "FAIL: the CMA-ES section, ls_bound_check or hpcopt_seed_for was not extracted whole"; FAIL=1
elif gcc -O0 -I"$CMD" -o "$CMD/test_cmaes_ls" test_cmaes_ls.c $CMAES_SRC/cmaes.c $CMAES_SRC/boundary_transformation.c \
       ../src/method_module/evaluationinterface.c ../src/method_module/ls_budget.c \
       ../src/method_module/sampling_space.c ../src/output/anytime.c $CM_INC -lm 2> "$CMD/build.log"; then
    mkdir "$CMD/cwd"
    ( cd "$CMD/cwd" && "$CMD/test_cmaes_ls" ) || FAIL=1
else
    echo "FAIL: test_cmaes_ls.c did not build"; head -20 "$CMD/build.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$CMD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1nd. NLopt DERIVATIVE-FREE LOCAL SEARCHES  (nlopt.SBPLX, BOBYQA, PRAXIS"
echo "      through callnlopt_ on a scripted objective: bounds, count, scale)"
echo "==================================================================="
# callnlopt_ is extracted VERBATIM with what it calls in localsolvers.c
# (fitnessfunction_nlopt, the ls_box and nlopt_dfo blocks, ls_bound_check, and
# nlopt_box_unscale, which callnlopt_ and fitnessfunction_nlopt call for the two
# gradient solvers and without which they do not link) and
# hpcopt_seed_for, and linked with the vendored NLopt 2.7.1, c-cmaes' boundary
# transformation, the evaluation entry, the budget guard and the anytime record
# as shipped (test_nlopt_dfo.c). On the 27 NIST problems from their official
# start points PRAXIS reported another count than the calls it made (42 of 54),
# made NaN iterates of NLopt's HUGE_VAL for a trial outside the box (10 of 54
# ended on ERROR[60]), and BOBYQA's rescaling left the box by an ulp (3 of 54).
( FAIL=0; load_gate_env || exit 1
NDD=$(mktemp -d)
ND_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../lib/gsl-1.14/include -I../src/method_module_fortran/eSS/localsolvers/c-cmaes/src -I../lib/nlopt/include"
NLOPT_LIB=$(cd ../lib/nlopt/lib64 && pwd -P)
LS=../src/method_module/localsolvers.c
awk '/^void callnlopt_\(/,/^}/' $LS > "$NDD"/callnlopt.inc
awk '/^double fitnessfunction_nlopt\(/,/^}/' $LS > "$NDD"/fitnessfunction_nlopt.inc
awk '/BEGIN ls_box/,/END ls_box/' $LS > "$NDD"/ls_box.inc
awk '/BEGIN nlopt_dfo/,/END nlopt_dfo/' $LS > "$NDD"/nlopt_dfo.inc
awk '/^static void ls_bound_check\(/,/^}/' $LS > "$NDD"/ls_bound_check.inc
awk '/^static void nlopt_box_unscale\(/,/^}/' $LS > "$NDD"/nlopt_box_unscale.inc
awk '/^long hpcopt_seed_for/,/^}/' ../src/method_module/common_solver_operations.c > "$NDD"/hpcopt_seed_for.inc
if [ "$(grep -c '^void callnlopt_(' "$NDD"/callnlopt.inc)" -ne 1 ] || [ ! -s "$NDD"/fitnessfunction_nlopt.inc ] || \
   [ ! -s "$NDD"/ls_bound_check.inc ] || [ ! -s "$NDD"/hpcopt_seed_for.inc ] || [ ! -s "$NDD"/nlopt_box_unscale.inc ]; then
    echo "FAIL: callnlopt_, fitnessfunction_nlopt, ls_bound_check, nlopt_box_unscale or hpcopt_seed_for was not extracted"; FAIL=1
elif gcc -O0 -I"$NDD" -o "$NDD/test_nlopt_dfo" test_nlopt_dfo.c \
       ../src/method_module_fortran/eSS/localsolvers/c-cmaes/src/boundary_transformation.c \
       ../src/method_module/evaluationinterface.c ../src/method_module/ls_budget.c \
       ../src/method_module/sampling_space.c ../src/output/anytime.c $ND_INC \
       -L"$NLOPT_LIB" -lnlopt -Wl,-rpath,"$NLOPT_LIB" -lm 2> "$NDD/build.log"; then
    mkdir "$NDD/cwd"
    ( cd "$NDD/cwd" && "$NDD/test_nlopt_dfo" ) || FAIL=1
else
    echo "FAIL: test_nlopt_dfo.c did not build"; head -20 "$NDD/build.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$NDD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1l. VEP ANALYTIC GRADIENT  (J^T R/||R|| against the finite differences"
echo "     it replaced)  [needs the CORE binary]"
echo "==================================================================="
# The VEP cost is f = ||R||, so the gradient is J^T R/||R||, and P1-P4 expose the
# residual Jacobian analytically. The interface used to ignore it and rebuild the
# gradient with 2*dim cost evaluations: at dim 85 that is 170 simulations per
# gradient, and a 60 s local search spent all of it on a handful of them.
#
# --derivcheck-vep asks for the gradient exactly as LBFGS/VAR1 does and, from a
# separate Jacobian call, rebuilds J^T R with its own loop over the column-major
# layout. What the script checks is that the two agree (a transposed read or a
# missing division breaks the identity), that f really is ||R|| -- the premise
# the formula rests on -- and that at params_true, where R vanishes exactly, the
# gradient comes back as an exact zero and not as 0/0.
#
# --fd runs the whole thing a second time with HPCOPT_VEP_FD_GRAD=1, which forces
# the old central-difference path, and compares the two gradients on the same
# points. It is included here, rather than left to the queue, because a VEP
# evaluation costs ~2 ms once numba has compiled -- the 0.5 s in the audit notes
# was the JIT compile of the FIRST call -- so the whole block runs in ~40 s. The
# comparison is the only thing that would catch a gradient that satisfies the
# identity and is still the gradient of the wrong function.
( FAIL=0; load_binary_env || exit 1
if ! have_component "VEP data"; then
    skip_component "VEP data" || FAIL=1
elif [ -f ../bin/paralleltestbed_CORE ]; then
    ( cd .. && python3 validation/validate_vep_gradient.py --fd ) || FAIL=1
else
    echo "SKIP: ../bin/paralleltestbed_CORE not built"
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1m. VEP NON-EVALUABLE POINT  (a NaN in ||R|| must not become g = 0)"
echo "==================================================================="
# call_to_obj_function_python treated "||R|| == 0" and "||R|| is not finite" in
# the same else branch and returned a gradient of ZEROS for both. The first is
# the optimum -- the residuals vanish. The second is a simulation that failed,
# and a zero gradient there is a stationary point as far as L-BFGS is concerned:
# the search stops and declares success at a point the model could not evaluate.
# It is the false-optimum shape already fixed on the AMIGO path and inside
# fitnessfunction_nlopt. The verdict now lives in vep_norm_verdict, and the
# non-evaluable case gets NO gradient and the DBL_MAX value convention.
#
# python_interface.c cannot be compiled here -- it needs Python.h and links
# against the interpreter -- which is why the decision was pulled out into a
# free function. Extract THAT function VERBATIM, as the blocks above do with
# theirs, so the test cannot drift from the shipped code.
( FAIL=0; load_gate_env || exit 1
VND=$(mktemp -d)
awk '/^int vep_norm_verdict/,/^}/' \
    ../benchmarks/python/python_interface.c > "$VND"/vep_norm_verdict.inc
if [ ! -s "$VND"/vep_norm_verdict.inc ] || \
   [ "$(grep -c 'VEP_NORM_NON_EVALUABLE' "$VND"/vep_norm_verdict.inc)" -lt 1 ]; then
    echo "FAIL: vep_norm_verdict was not extracted from python_interface.c"
    echo "      (renamed, made static, or the non-evaluable case is gone)"
    FAIL=1
elif gcc -O0 -Wall -o "$VND"/test_vep_norm_verdict test_vep_norm_verdict.c \
        -I"$VND" -I../benchmarks/python -lm 2>/dev/null; then
    "$VND"/test_vep_norm_verdict || FAIL=1
else
    echo "FAIL: test_vep_norm_verdict.c did not build"; FAIL=1
fi
rm -rf "$VND"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1n. GAUSS-NEWTON HESSIAN LAYOUT  (dsyrk trans/lda vs the real Jacobian)"
echo "==================================================================="
# The Jacobian the benchmarks hand back is column-major m x n (residual-major),
# not the row-major n x n the old dsyrk("N", lda=n) call assumed. Contrasts the
# old call against the fixed one ("T", lda=m) on a hand-computed 2*J^T*J with
# m != n, so the two conventions cannot coincide by accident.
( FAIL=0; load_gate_env || exit 1
GHD=$(mktemp -d)
if gcc -O0 -o "$GHD"/test_gn_hessian test_gn_hessian.c -lopenblas -lm 2>/dev/null; then
    "$GHD"/test_gn_hessian || FAIL=1
else
    echo "FAIL: test_gn_hessian.c did not build"; FAIL=1
fi
rm -rf "$GHD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1o. PEtab GRADIENT CONTRACT  (a failed adjoint returns its cost, not"
echo "     DBL_MAX)  [needs the benchmark .so]"
echo "==================================================================="
# The one thing validate_petab.py cannot show: it reads the cost out of a
# separate cost-only call, so it never sees what the PRODUCTION gradient call
# returns when the adjoint solve does not converge. This loads the .so with
# ctypes, sets PARPE_OPTION_SOLVE=0 -- the mode benchmark_cellcycle_petab_dl.c
# sets for nlopt.LBFGS / VAR1 / fides -- and reads `value` and `size_gradient`
# straight out of cost_eval_petab.
#
# TWO points, because one of them cannot fail the way the other can:
#   - the bounds midpoint, where v4.0.0's backward solve does NOT converge:
#     the contract is a FINITE cost with size_gradient 0, "this cost, and no
#     derivative here". The bug this guards against is the wrapper throwing and
#     the catch writing DBL_MAX, which turns a point the search can evaluate
#     into a forbidden one;
#   - the bench-4 default point (nominal:0.01:12345), where it DOES converge:
#     the contract is a finite cost WITH a gradient. Without this second point
#     a benchmark that had stopped producing gradients everywhere would pass.
# --expect is mandatory in that script (exit 2 without it) precisely so that
# neither of these can degrade into a print. It costs ~35 s + ~12 s, which is
# why only these two run here and the rest of the PEtab battery stays in the
# queue. It needs env_vars_export.sh and the built .so, not the CORE binary.
#
# BOTH ENVIRONMENTS, and in this order, which is the one thing about this block
# that is not obvious. The .so needs what env_vars_export.sh exports, so
# load_binary_env has to run; but the second point is the PEtab NOMINAL vector,
# which is read from the problem's HDF5 with h5py, and h5py exists only in the
# gate interpreter (python 3.10) -- python 3.9.9, the one the CORE binary is
# linked against, has none. So: take the gate python first and remember the
# interpreter, then let load_binary_env set up the libraries around it.
( FAIL=0
load_gate_env || exit 1
PETAB_PY=$(command -v python3)
load_binary_env || exit 1
PETAB_SO=../benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin/lib_cell_cycle_petab_bench.so
if ! have_component "PLANG problems"; then
    skip_component "PLANG problems" || FAIL=1
elif [ -f "$PETAB_SO" ]; then
    ( cd .. && "$PETAB_PY" validation/petab_gradient_absent.py \
        --bench 4 --point midpoint --expect finite-nograd ) || FAIL=1
    ( cd .. && "$PETAB_PY" validation/petab_gradient_absent.py \
        --bench 4 --expect finite-grad ) || FAIL=1
else
    echo "SKIP: $PETAB_SO not built"
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1p. --dump-config  (the parsed configuration is printable, stable, and"
echo "     honest about an input the parser refuses)  [needs the CORE binary]"
echo "==================================================================="
# The measuring instrument for the XML/JSON parity work. The binary parses an
# input with the very same loader a real run uses, prints what ended up in
# experiment_total as sorted key=value lines, and exits -- so an XML input and
# its JSON twin are compared with `diff` instead of with two runs, and a
# difference names its field instead of showing up as a different best value
# three hours later.
#
# Nothing here checks that the numbers are RIGHT; nothing in this file knows
# what right would be. It checks the three properties the instrument must have
# before anything can be measured with it: that it reads the configuration at
# all, that it is a function of its input (the same file twice, byte for byte,
# or a diff of two dumps would show noise as difference), and that an input the
# validator rejects exits with the validator code instead of being dumped as a
# half-filled configuration with rc=0.
#
# It runs the binary WITHOUT mpirun, which is why the dispatch sits before
# MPI_Init in main_file.c: a dump that needed the launcher could not be taken
# from a shell loop over a directory of inputs, which is what it exists for.
( FAIL=0; load_binary_env || exit 1
bash test_dump_config.sh || FAIL=1
# ...and the instrument prints every field the grammar has, so nothing can be
# parsed on one route and missed by every diff (validation/test_dump_completeness.py)
python3 test_dump_completeness.py || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1q. VEP GRADIENT GUARD  (a non-evaluable residual must not take the"
echo "     finite-difference fallback)  [needs libpython3.9]"
echo "==================================================================="
# Phase-3 gate amendment, fix 1: call_to_obj_function_python's
#
#     } else if (exp1->execution.compute_gradient) {
#
# was unguarded, so a point whose residuals came back non-finite
# (point_not_evaluable, set earlier in the same function by the
# vep_norm_verdict check on ||R||) still fell into the central-difference
# fallback below it and came back with a full gradient -- size_grad == dim,
# res->g != NULL -- even though the value was already DBL_MAX. That is the
# false-optimum shape vep_norm_verdict (block 1m) exists to prevent, reached
# through the branch grad_from_jacobian does not guard: any run without an
# analytic Jacobian (P5-P8, or HPCOPT_VEP_FD_GRAD=1) that also asks for
# compute_gradient on a failed point took it.
#
# This links the REAL benchmarks/python/python_interface.c -- not a copy --
# against a two-line stub Python module (vep_gradient_guard_stub.py) whose
# residuals_function returns a NaN and which defines no
# residuals_jacobian_function, so vep_analytic_gradient_available() is false
# and the run takes exactly the grad_from_jacobian == 0 path. That needs
# Python.h and libpython3.9 to link, which is why it runs in load_binary_env
# rather than alongside block 1m (vep_norm_verdict alone needs neither).
( FAIL=0; load_binary_env || exit 1
VGG=$(mktemp -d)
PYTHON_INC=/opt/cesga/2020/software/Core/python/3.9.9/include/python3.9
PYTHON_LIB=/opt/cesga/2020/software/Core/python/3.9.9/lib
if gcc -O0 -Wall -o "$VGG"/test_vep_gradient_guard test_vep_gradient_guard.c \
        ../benchmarks/python/python_interface.c \
        -I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../benchmarks/python \
        -I"$PYTHON_INC" -L"$PYTHON_LIB" -lpython3.9 -lm 2>/dev/null; then
    PYTHONPATH=$(pwd) "$VGG"/test_vep_gradient_guard || FAIL=1
else
    echo "FAIL: test_vep_gradient_guard.c did not build"; FAIL=1
fi
rm -rf "$VGG"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1r. XML/JSON INPUT PARITY  (a JSON input and its XML twin must parse"
echo "     to the same configuration)  [needs the CORE binary]"
echo "==================================================================="
# The claim the JSON front end makes is that a .json input says the same thing
# as the .xml it mirrors -- json_input.c has no parser of its own, it builds an
# XML document and hands it to the same field-mapping code. Until block 1p
# there was no way to check that claim except by running both and comparing
# results, which is slow and blind to every field the chosen run does not
# exercise. This block dumps both and asserts the dumps are BYTE-IDENTICAL.
#
# It also asserts the CONTENT each case is about, not only the identity: two
# dumps agree trivially when both loaders ignored the element under test, and an
# unparsed <point> looks exactly like an input that has none.
#
# python3 here is the binary environment's 3.9.9 -- the script is pure stdlib on
# purpose, so that it runs next to the binary it drives instead of needing the
# gate interpreter and a second environment.
( FAIL=0; load_binary_env || exit 1
python3 test_json_input.py || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1s. SHARED INPUT PARSER  (the hardenings both formats depend on)"
echo "     [needs the CORE binary]"
echo "==================================================================="
# input_module.c is the single field-mapping layer BOTH input formats reach --
# the JSON front end builds an XML document and hands it here -- so a hole in
# this layer is a hole in both. This block aims at it from the XML side, where
# there is no conversion in the way; block 1r covers the JSON side.
#
# The three it owns, each of which was true before this task:
#   * a <point> longer than the 100000-byte block it is copied into overflowed
#     that block (120 kB of coordinates came back as "double free or
#     corruption", naming no field), because the memmove carried no length;
#   * <combination> 7 was accepted and carried all the way into the solver,
#     where every kernel branches with `.eq. 1` / `.eq. 2` and no else, so the
#     run silently used whatever the combination arrays already held;
#   * an absent <regenerate> left its struct member uninitialised.
#
# Like 1p and 1r it runs through --dump-config, so no mpirun and no benchmark:
# the parse is over before MPI_Init.
( FAIL=0; load_binary_env || exit 1
bash test_input_battery.sh || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1t. JSON INPUT SCHEMA  (every shipped JSON input is in the grammar,"
echo "     and the generated artefacts still match the table)"
echo "==================================================================="
# inputs/json/schema.json and include/input/input_fields.h are both GENERATED
# from the field table in tools/input_fields.py -- the single list of what the
# parser actually reads. Three things drift here and nothing else notices:
#
#   * a shipped input can use a field the table forgot, so the schema calls a
#     good input bad;
#   * a shipped input can use a field that is not in the grammar at all, which
#     is not a parse failure but an element the parser never looks at -- the
#     run then proceeds with a setting its author believes they changed;
#   * the table can be edited without regenerating the two artefacts, so the
#     unknown-key check in C and the schema stop describing the same grammar.
#
# The block also asserts three REFUSALS, because a schema that accepted every
# document would pass the first loop and say nothing.
#
# It runs in the GATE environment for the jsonschema module (4.17.0, draft-07)
# that python/3.10.8 has; without it the script falls back to its own validator
# for the keywords this schema uses. No binary, no mpirun, no benchmark: this
# is the cheapest block in the file and the first one to go red when the input
# grammar drifts.
( FAIL=0; load_gate_env || exit 1
( cd .. && python3 validation/test_json_schema.py ) || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1u. SHIPPED-INPUT ROUND TRIP  (every inputs/**/*.xml, turned into JSON"
echo "     by the generator, parses to the same configuration)  [CORE binary]"
echo "==================================================================="
# Block 1r proves XML == JSON on hand-written twins: a few inputs, each written
# twice by hand, each aimed at one element. This one proves it on the inputs the
# library ships. For every inputs/**/*.xml it asks tools/gen_json_inputs.py for the
# JSON twin, dumps BOTH with --dump-config, and requires the two dumps to be
# byte-identical -- so the claim "the JSON input says the same thing as the XML"
# is checked over the whole corpus instead of over the handful of fields a
# hand-written case happens to name.
#
# It is a test of the GENERATOR as much as of the front end, and the two are
# separable by what it prints: a shape the generator cannot express (a repeated
# <point>, an fx attribute, a Fortran "-5d0", the "-inf" of <cl>) comes back as a
# differing line naming the field, in the input it came from.
#
# 28 inputs are SKIPPED and named in the script with the reason: the binary is
# built with MPI2 and extract_element_method exits 31 for <method
# name="ScatterSearch"> and <method name="shade"> before there is any
# configuration to print. The list cannot rot -- a skipped input that starts
# dumping, or an unlisted one that stops, fails the block.
#
# The last case is SYNTHETIC and that is the point: no shipped input writes
# <seed>, <finish>, <initiate>, <intens>, <regenerate>, the merit/distance
# filter block or a <point fx="...">, so a sweep over the shipped corpus alone
# would leave exactly the fields this task added to the generator unmeasured.
#
# Like 1p, 1r and 1s it runs through --dump-config: no mpirun, no benchmark, the
# parse is over before MPI_Init.
( FAIL=0; load_binary_env || exit 1
python3 test_input_parity.py || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1uc. SHIPPED JSON IS WHAT ITS GENERATORS WRITE  (inputs/json and"
echo "      inputs/campaign_json under --check; nothing written into the tree)"
echo "==================================================================="
# Block 1u proves the generator's OUTPUT says the same thing as each XML; it
# never looks at the JSON files that are checked in. This block does, the way
# block 6 does for inputs/nist: rebuild in memory, compare with disk, name what
# differs. A hand edit to a shipped JSON, or a generator change without a
# regeneration, fails here by file name instead of surviving as a silent drift.
( FAIL=0; load_gate_env || exit 1
# ...and the generator's own rules, on the shapes no shipped input has
# (validation/test_gen_json_inputs.py: names stay text, block text is
# dropped with a note, only <point> repeats, the convert command)
python3 test_gen_json_inputs.py || FAIL=1
python3 ../tools/gen_json_inputs.py --check || FAIL=1
python3 ../tools/gen_campaign_json.py --check || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1us. SEQUENTIAL-BUILD INPUT PARITY  (1p, 1r, 1s and 1u on a binary"
echo "      built without MPI)  [a sequential CORE binary]"
echo "==================================================================="
# ScatterSearch and shade run only in a build without MPI: the MPI binary
# refuses them with ERROR[31] before it has a configuration to print, so for
# the 28 shipped inputs that name them blocks 1p and 1u can only say that both
# routes exit 31. This block runs the input scripts on a SEQUENTIAL binary,
# where those 28 dump and are compared with their twins, the other inputs are
# the ones refused (ERROR[32]), and the 1p/1r/1s fixtures are measured under
# ScatterSearch (each script asks the binary which build it is).
#
# The binary is $HPCOPT_SEQ_BIN, else bin/paralleltestbed_CORE_gnu-seq (the
# Makefile's TOOLCHAIN=gnu-seq), else bin/paralleltestbed_CORE_gnu-seq_cmake
# (CMake's name for that toolchain). The default `make BENCH=CORE` builds none
# of them, so with none present the block SKIPs and says so; a gate that has to
# measure the sequential side sets HPCOPT_SEQ_BIN (the CMake recipe of the
# cluster guide builds one out of tree in a minute).
( FAIL=0; load_binary_env || exit 1
SEQBIN="${HPCOPT_SEQ_BIN:-}"
if [ -z "$SEQBIN" ]; then
    for _c in ../bin/paralleltestbed_CORE_gnu-seq ../bin/paralleltestbed_CORE_gnu-seq_cmake; do
        if [ -x "$_c" ]; then SEQBIN=$_c; break; fi
    done
fi
if [ -z "$SEQBIN" ] || [ ! -x "$SEQBIN" ]; then
    echo "SKIP: no sequential CORE binary (set HPCOPT_SEQ_BIN, or build TOOLCHAIN=gnu-seq)"
    exit 0
fi
# the scripts change to the repo root: the path has to survive that
case "$SEQBIN" in /*) ;; *) SEQBIN="$(cd "$(dirname "$SEQBIN")" && pwd)/$(basename "$SEQBIN")" ;; esac
echo "sequential binary: $SEQBIN"
HPCOPT_BIN="$SEQBIN" bash test_dump_config.sh || FAIL=1
HPCOPT_BIN="$SEQBIN" python3 test_dump_completeness.py || FAIL=1
HPCOPT_BIN="$SEQBIN" python3 test_json_input.py || FAIL=1
HPCOPT_BIN="$SEQBIN" bash test_input_battery.sh || FAIL=1
HPCOPT_BIN="$SEQBIN" HPCOPT_EXPECT_BUILD=seq python3 test_input_parity.py || FAIL=1
HPCOPT_BIN="$SEQBIN" python3 test_input_matrix.py || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1um. FIELD-MUTATION MATRIX  (every field of the grammar, mutated, on"
echo "      both routes: dump, exit code and stderr identical)  [CORE binary]"
echo "==================================================================="
# Blocks 1r and 1u compare XML and JSON on inputs that are right; this one does
# it on inputs that are wrong as well, which is where a converter and a loader
# can disagree without either looking broken. For each field of
# tools/input_fields.py: absent, empty, another valid value, an invalid one,
# "default", and the spellings only JSON has next to the XML text each must
# equal -- plus what the table says must happen (the ERROR[nn] of a missing
# required field, ERROR[44] naming the element, the value in the dump), and the
# JSON-only refusals naming their path. A third route, the twin the generator
# writes from each XML, must agree as well. About 560 cases, ~25 s;
# --dump-config only, no mpirun. Block 1us runs it on a sequential binary too.
( FAIL=0; load_binary_env || exit 1
python3 test_input_matrix.py || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1ud. CAMPAIGN INPUTS  (tools/derive_input.py, and the sed lines of the"
echo "      2026-09-29 drivers it replaces)  [CORE binary; HPCOPT_SEQ_BIN]"
echo "==================================================================="
# New campaigns derive each run's input from a JSON twin with key-path
# overrides instead of editing an XML template with sed. This asserts the
# tool's rules and that, for twelve configurations of the two drivers, the
# settings given by name produce the configuration their sed lines produced --
# the run_arm.sh half (ScatterSearch, shade) on a sequential binary when
# $HPCOPT_SEQ_BIN names one, reported as not checked otherwise.
( FAIL=0; load_binary_env || exit 1
python3 test_derive_input.py || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1ls. LOG SEARCH  (<log_search>: both routes, the setup's refusals and"
echo "      runs of the log variant)  [CORE binary; HPCOPT_SEQ_BIN]"
echo "==================================================================="
# <log_search> 1 from the input to the run,
# on each binary given -- the build is asked, not assumed: the XML and the JSON
# twin dump the same run.log_search, anything but 0/1 is ERROR[44]; the setup
# refuses another method (the MPI build: saCeSS, coshade), <log_scale> 0 and
# integer variables with ERROR[66] and an unsupported local solver in any of the
# three slots with ERROR[67], the cause on stderr and the same on both routes;
# and on the sequential build ScatterSearch + dhc and shade on a roulette run the
# log variant on BBOB f1 d4 with HPCOPT_CHECK_BOX=1: rc 0, the stdout line,
# results.json run.log_search 1 and a natural /global/x in [lb, ub], with the
# natural twin printing nothing new and recording 0. No mpirun: the MPI binary is
# refused at setup, as a singleton. The sequential half is $HPCOPT_SEQ_BIN.
( FAIL=0; load_binary_env || exit 1
LSB=""
B=${HPCOPT_BIN:-../bin/paralleltestbed_CORE}
[ -x "$B" ] && LSB="$B"
if [ -n "${HPCOPT_SEQ_BIN:-}" ] && [ -x "$HPCOPT_SEQ_BIN" ] && [ "$HPCOPT_SEQ_BIN" != "$B" ]; then
    LSB="$LSB $HPCOPT_SEQ_BIN"
fi
if [ -z "$LSB" ]; then
    echo "SKIP: no CORE binary to run (build bin/paralleltestbed_CORE, or give HPCOPT_SEQ_BIN)"
else
    python3 test_log_search_input.py $LSB || FAIL=1
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1vt. A TARGET THE START ALREADY MEETS  (<vtr> <= the initial best:"
echo "      ScatterSearch and shade say so)  [HPCOPT_SEQ_BIN]"
echo "==================================================================="
# ScatterSearch and shade stop at their first stopping check when the best of
# the initial population is <= <vtr> and report the target reached, having done
# next to nothing -- right as far as the code can tell, so nothing said the
# input was wrong: a <vtr> of 0 (several shipped templates) on a cost that can
# be negative (PEtab_PL_v4_0_0) stops at its first negative value. Both methods
# on BBOB f1 d4 (test_vtr_at_start.py): <vtr> 1e300 warns once on stderr,
# naming the initial best and the <vtr>; <vtr> -1e30 does not. And a <vtr> of 0
# met later by a negative cost (BBOB f2 d4, positive at the start, below 0
# after the first local search) warns once at the end of the run, naming the
# negative best (vtrmetatend_). Sequential builds only (an MPI binary is
# skipped); the sequential binary is $HPCOPT_SEQ_BIN, or the one ctest hands
# over as $HPCOPT_BIN.
( FAIL=0; load_binary_env || exit 1
VTB=""
for _b in "${HPCOPT_SEQ_BIN:-}" "${HPCOPT_BIN:-}"; do
    [ -n "$_b" ] && [ -x "$_b" ] && case " $VTB " in *" $_b "*) ;; *) VTB="$VTB $_b" ;; esac
done
if [ -z "$VTB" ]; then
    echo "SKIP: no sequential CORE binary to run (give HPCOPT_SEQ_BIN)"
else
    python3 test_vtr_at_start.py $VTB || FAIL=1
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1la. LOG SEARCH x ANYTIME RECORD  (the campaign's two features on its own"
echo "      kind of run: AMIGO B2, both spaces)  [HPCOPT_SEQ_BIN; ~3 minutes]"
echo "==================================================================="
# The 2026-10-20 campaign runs eSS and eLSHADE+ in both search spaces
# (<log_search>, block 1ls) and credits every run with what its anytime record
# (block 1at) had found by <maxtime>; each feature has its own block, and this one
# holds them to each other. Four short runs of AMIGO B2 side by side, from the
# shipped template edited as the campaign's runner edits it, HPCOPT_CHECK_BOX=1:
# ScatterSearch + dhc and shade on the dhc / nl2sol.dn2gb roulette with
# HPCOPT_SHADE_NP0=100, each with <log_search> 1 and 0 (test_log_search_anytime.py):
# rc 0; the LOG SEARCH line word for word in the log runs and nowhere else; the NP0
# line on stdout and in the logfile of the shade runs; log_search and shade_np0 in
# both merged files; /worker_0/anytime there, not empty, the JSON record's rows;
# check_anytime.py --require-equal on each run (instrumented: the record is the
# running minimum of every counted evaluation and counts what the method counts);
# the last record fx == /global/fx; every x of both files in [lb, ub]; and each
# pair of twins evaluating the same first 100 costs in the same order. It fails on
# a binary that has only one of the two features. The runs need the binary's
# environment and the checks the gate python: two subshells. LA_MAXTIME (s)
# replaces the 120 s of each run. The sequential half is $HPCOPT_SEQ_BIN.
if ! have_component "libAMIGO kernel"; then
    skip_component "libAMIGO kernel" || FAIL=1
else
LA_DIR=$(mktemp -d)
( FAIL=0; load_binary_env || exit 1
LSB=""
B=${HPCOPT_BIN:-../bin/paralleltestbed_CORE}
[ -x "$B" ] && LSB="$B"
if [ -n "${HPCOPT_SEQ_BIN:-}" ] && [ -x "$HPCOPT_SEQ_BIN" ] && [ "$HPCOPT_SEQ_BIN" != "$B" ]; then
    LSB="$LSB $HPCOPT_SEQ_BIN"
fi
if [ -z "$LSB" ]; then
    echo "SKIP: no CORE binary to run (build bin/paralleltestbed_CORE, or give HPCOPT_SEQ_BIN)"
    echo "no CORE binary" > "$LA_DIR/SKIP"
else
    python3 test_log_search_anytime.py run "$LA_DIR" $LSB || FAIL=1
fi
exit $FAIL ) || FAIL=1
( FAIL=0; load_gate_env || exit 1
python3 test_log_search_anytime.py check "$LA_DIR" || FAIL=1
exit $FAIL ) || FAIL=1
rm -rf "$LA_DIR"
fi

echo
echo "==================================================================="
echo " 1v. PER-RANK JSON PART  (<json_output>: the layout one rank writes,"
echo "     parsed back with the json module)"
echo "==================================================================="
# src/output/output_json.c buffers the convergence curve while the run improves
# and writes part_id<idp>.json once, at the end. Three encodings break that file
# rather than merely making it ugly, and no ordinary run exercises any of them:
# DBL_MAX, which is how this library spells "no value" and which %.17g writes as
# 1.7976931348623157e+308; NaN, which is not JSON at all and makes the whole
# document unparseable; and a logfile full of quotes, backslashes, control bytes
# and UTF-8. A fourth thing no run shows is the shape itself -- two callers feed
# the recording hook with different halves of the same point, and only the
# improving ones may join the curve.
#
# So the REAL module is compiled here -- output_json.c plus csv_table.c, the
# reader it shares with the HDF5 writer -- driven through jsonout_end_for_test,
# and the part it writes is handed to python's json. The C side asserts nothing
# about the layout on purpose: the verdict belongs to the parser, which is the
# only consumer that will ever matter.
#
# No -DMPI2 and no HDF5 on the command line, deliberately: the JSON module must
# depend on neither, and a build that needed them would fail right here.
# coshade_collective.c is the third source: the writer reads the COSHADE
# telemetry records through its accessors (task 9), and they live outside that
# file's #ifdef MPI2 precisely so that this build -- no MPI, no HDF5 -- links.
( FAIL=0; load_gate_env || exit 1
JSOND=$(mktemp -d)
if gcc -O0 -o "$JSOND/test_output_json_part" test_output_json_part.c \
       ../src/output/output_json.c ../src/output/csv_table.c \
       ../src/method_module/eSS/coshade_collective.c ../src/output/anytime.c \
       ../src/method_module/shade_np0.c \
       -I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -lm; then
    if PART=$("$JSOND/test_output_json_part" "$JSOND"); then
        python3 - "$PART" <<'PYJSON' || FAIL=1
import json, sys

fails = []
def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        fails.append(what)

with open(sys.argv[1], "rb") as fh:
    d = json.loads(fh.read().decode("utf-8"))

ok(d["idp"] == 1, "idp is the rank that wrote the part")
ok(d["is_master"] == 0, "is_master is 0 on a worker")

r = d["run"]
ok(r["dim"] == 3, "run.dim")
ok(r["benchmark_type"] == 'unit"test', "run.benchmark_type survives the quote")
ok(r["VTR"] is None, "a DBL_MAX VTR is null, not 1.79e308")
ok(r["maxtime"] is None, "a NaN maxtime is null, which would not even parse")
ok(r["VTR_default"] == -1.0e10 and isinstance(r["VTR_default"], float),
   "a real double is still a number, and still a double")
ok(r["n_run"] == 1 and isinstance(r["n_run"], int), "run.n_run is an integer")

c = d["convergence"]
ok(len(c["fx"]) == 2, "2 convergence rows out of 3 recorded points")
ok(c["fx"] == [10.0, 5.0] and all(isinstance(v, float) for v in c["fx"]),
   "only the improvements joined the curve, and fx stays a double")
ok(c["time"] == [1.0, 3.0] and all(isinstance(v, float) for v in c["time"]),
   "convergence.time, as doubles")
ok(c["n_eval"] == [100, 300] and all(isinstance(v, int) for v in c["n_eval"]),
   "convergence.n_eval is a list of integers")

b = d["best"]
ok(b["fx"] == 5.0 and isinstance(b["fx"], float),
   "best.fx is the LAST improvement, as a double")
ok(b["time"] == 3.0 and b["n_eval"] == 300, "best.time and best.n_eval")
ok(isinstance(b["x"], list) and len(b["x"]) == 3
   and all(isinstance(v, float) for v in b["x"]),
   "best.x has dim entries, all doubles")
ok(b["x"] == [4.5, -5.5, 6.5],
   "best.x is the vector of the last improvement, not of the worse point")

cv = d["csv"]["convergence"]
ok(sorted(cv) == sorted(["Time", "BestFx", "N_evals",
                         "N_Call_Local_solver", "N_Migration"]),
   "the CSV keys are the CSV header")
ok(cv["N_evals"] == [100, 300] and all(isinstance(v, int) for v in cv["N_evals"]),
   "N_evals comes out of the CSV as an integer, not 100.0")
ok(all(isinstance(v, int) for v in cv["N_Migration"] + cv["N_Call_Local_solver"]),
   "the other counting columns are integers too")
ok(cv["BestFx"] == [10.0, 5.0] and cv["Time"] == [0.5, 1.5]
   and all(isinstance(v, float) for v in cv["BestFx"] + cv["Time"]),
   "the measured columns stay doubles even when the value is a round number")
ok(d["csv"]["gantt"] == {} and d["csv"]["hyper_gantt"] == {}
   and d["csv"]["percentage"] == {},
   "an absent CSV is an empty object, not a missing key")

expected = ('run said "hi" and used a \\ backslash\n'
            '\ttabbed line, control byte \x01 here\n'
            'utf-8: \u00f1 \u20ac\n')
ok(d["log"] == expected,
   "the logfile round-trips through the escaper byte for byte")

a = d.get("anytime")
ok(isinstance(a, dict) and a == {"time": [0.25, 1.0], "n_eval": [1, 3], "fx": [7.0, 3.5]},
   "anytime holds the record's two rows, as the module made them: %r" % (a,))
ok(isinstance(a, dict) and all(isinstance(v, float) for v in a["time"] + a["fx"])
   and all(isinstance(v, int) for v in a["n_eval"]),
   "anytime: time and fx are doubles, n_eval integers")
with open(sys.argv[1].replace("part_id1.json", "part_id2.json"), "rb") as fh:
    d2 = json.loads(fh.read().decode("utf-8"))
ok("anytime" in d2 and d2["anytime"] is None,
   "anytime is null, not absent, when the record is off (nonlinear constraints)")

sys.exit(1 if fails else 0)
PYJSON
    else
        echo "FAIL: test_output_json_part did not write a part"; FAIL=1
    fi
else
    echo "FAIL: test_output_json_part.c did not build"; FAIL=1
fi
rm -rf "$JSOND"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1w. MERGED RESULTS  (results.json and results.h5 from a 3-rank run)"
echo "     [needs the CORE binary; ~2 minutes]"
echo "==================================================================="
# Block 1v drives the JSON part WRITER through a unit test, and it can: a part
# is one process emptying a buffer. The merge is not that shape. It is rank 0
# reading files three processes wrote, after a barrier, with a result struct
# that only exists once updateresultsess_ has reduced every rank into it -- and
# the three defects it closes are all defects of exactly that situation:
#
#   O1  the merged file used to be CREATED FIRST and filled afterwards, so a run
#       where no rank produced a part left an 888-byte results.h5 that looks
#       like a result (5 runs out of 12 in the shcmp campaign);
#   O2  the merge unlinked every part_id*.h5 in the directory, including the
#       ones it had skipped;
#   O3  the per-run reset freed four of the five paths the run allocates.
#
# None of the three is reachable from a single-process unit test, so the run IS
# the fixture: inputs/bbob_validate.xml, shortened, under mpirun -np 3 on the
# login node, with both single-file formats switched on. The assertions are in
# test_output_merge.py and the heaviest of them is the parity one -- every field
# of `run` and of `global` has to read the same in results.json and in
# results.h5, which is the entire point of phase 5.
#
# The suite's function range (1..24 here) is hard-coded in setup_benchmarks_HPC.c
# and no input shortens it, so the sweep is 24 runs of 1 second rather than the
# 2 the plan asked for. That is a cost, and it buys the one thing a single run
# cannot show: 24 merges in a row in one process, which is where a reset that
# does not reset shows up.
#
# TWO ENVIRONMENTS, therefore two subshells. The binary is linked against
# python/3.9.9 and h5py lives in python/3.10.8; loading either breaks the other.
# The first subshell runs, the second reads, and they hand over through a file.
MERGED_DIR=$(mktemp -d)
( FAIL=0; load_binary_env || exit 1
LDD_MISSING=
if [ -x ../bin/paralleltestbed_CORE ]; then
    LDD_MISSING=$( ( cd .. && ldd bin/paralleltestbed_CORE ) 2>/dev/null | grep "not found" )
fi
if [ ! -x ../bin/paralleltestbed_CORE ]; then
    echo "SKIP: ../bin/paralleltestbed_CORE not built"
elif [ -n "$LDD_MISSING" ]; then
    echo "SKIP: the CORE binary cannot resolve its shared libraries here:"
    printf '%s\n' "$LDD_MISSING" | sed 's/^/      /'
elif ! command -v mpirun >/dev/null 2>&1; then
    echo "SKIP: mpirun is not on PATH, so a 3-rank run cannot be started"
else
    # The shipped input, changed in four places and nowhere else: the noiseless
    # suite (24 functions instead of 30), one repetition, one second, and
    # <json_output> next to the <hdf5_output> it already had. Deriving it from
    # the shipped file rather than pasting a copy is deliberate -- a copy would
    # go stale the first time bbob_validate.xml changes.
    sed -e 's#<typebench> noiseBBOB_suite #<typebench> noiselessBBOB_suite #' \
        -e 's#<id> 101 #<id> 1 #' \
        -e 's#<maxtime> 3 #<maxtime> 1 #' \
        -e 's#<n_run> 2 #<n_run> 1 #' \
        -e 's#<hdf5_output> 1 </hdf5_output>#<hdf5_output> 1 </hdf5_output>\n        <json_output> 1 </json_output>#' \
        ../inputs/bbob_validate.xml > "$MERGED_DIR/in.xml"
    if ! grep -q "json_output" "$MERGED_DIR/in.xml"; then
        echo "FAIL: inputs/bbob_validate.xml no longer matches the edits this block"
        echo "      makes to it; the run would not have exercised <json_output>."
        FAIL=1
    else
        # FROM THE REPO ROOT: the binary needs ./lib/misqp/gnu/libmisqp.so, a
        # DT_NEEDED entry with a slash in it, which the loader resolves against
        # the current directory and nowhere else.
        ( cd .. && mpirun -np 3 --oversubscribe ./bin/paralleltestbed_CORE \
              "$MERGED_DIR/in.xml" "$MERGED_DIR/out" ) > "$MERGED_DIR/run.log" 2>&1
        rc=$?
        if [ "$rc" -eq 127 ]; then
            echo "SKIP: rc=127 -- the binary could not be loaded (missing shared library)"
            sed -n '1,3p' "$MERGED_DIR/run.log" | sed 's/^/      /'
        elif [ "$rc" -ne 0 ]; then
            echo "FAIL: the 3-rank run came back rc=$rc"
            tail -20 "$MERGED_DIR/run.log" | sed 's/^/      /'
            FAIL=1
        else
            : > "$MERGED_DIR/ran"
        fi
    fi
fi
exit $FAIL ) || FAIL=1
( FAIL=0
if [ -f "$MERGED_DIR/ran" ]; then
    load_gate_env || exit 1
    python3 test_output_merge.py "$MERGED_DIR" || FAIL=1
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1cc. COSHADE 3-RANK RUN  (collective init, settings, lineage, adaptation)"
echo "     [needs the CORE binary; ~1 minute]"
echo "==================================================================="
# Block 1w proves the merge (results.json/results.h5) on saCeSS. This block is
# the phase-11 equivalent for coshade: the shipped inputs/coshade_bbob_validate.xml
# (BBOB f15 dim 10, seeded, <maxtime> at the COSHADE_TIME_UNSET sentinel so the
# stop is eval-bounded) under mpirun -np 3 on the login node, asserting the log
# lines the method actually prints (see Task 7: Collective init, Settings,
# Roulette, LPSR, COSHADE adapt, Reception) and that results.h5 carries the two
# worker groups. Same two-subshell shape as block 1w: the binary environment
# runs it, the gate environment (h5py) reads it, handed over through a file.
# The binary: pick_mpi_bin ($HPCOPT_MPI_BIN, else an MPI $HPCOPT_BIN, else
# ../bin/paralleltestbed_CORE).
COSHADE_DIR=$(mktemp -d)
( FAIL=0; load_binary_env || exit 1
CC_BIN=$(pick_mpi_bin)
echo "binary: $CC_BIN"
if [ ! -x "$CC_BIN" ]; then echo "SKIP: $CC_BIN not built"
elif ! command -v mpirun >/dev/null 2>&1; then echo "SKIP: mpirun is not on PATH"
else
    ( cd .. && mpirun -np 3 --oversubscribe "$CC_BIN" \
          inputs/coshade_bbob_validate.xml "$COSHADE_DIR/out" ) > "$COSHADE_DIR/run.log" 2>&1
    rc=$?
    if [ "$rc" -ne 0 ]; then
        echo "FAIL: the 3-rank coshade run came back rc=$rc"; tail -20 "$COSHADE_DIR/run.log" | sed 's/^/      /'; FAIL=1
    else
        : > "$COSHADE_DIR/ran"
    fi
    # A BUDGET THAT ENDS BEFORE THE FIRST LOCAL SEARCH. With an empty <solver>
    # the solver name is only written by the roulette, so the final refinement
    # of a worker that never ran an arm used to dispatch on an empty name and
    # STOP 13 (seen once in 40 three-hour runs). 300 evaluations end the run
    # right after the collective phase: rc must be 0 and the refinement named.
    sed -e 's#<maxevaluation>[^<]*</maxevaluation>#<maxevaluation> 300 </maxevaluation>#' \
        ../inputs/coshade_bbob_validate.xml > "$COSHADE_DIR/short.xml"
    ( cd .. && mpirun -np 3 --oversubscribe "$CC_BIN" \
          "$COSHADE_DIR/short.xml" "$COSHADE_DIR/out_short" ) > "$COSHADE_DIR/short.log" 2>&1
    rc=$?
    if [ "$rc" -ne 0 ] || grep -a -q "not dispatched" "$COSHADE_DIR/short.log"; then
        echo "FAIL: coshade with a budget shorter than the first local search came back rc=$rc"
        grep -a "not dispatched\|Final local refinement" "$COSHADE_DIR/short.log" | cut -c1-160 | sed 's/^/      /'; FAIL=1
    else
        echo "ok  : budget shorter than the first local search: rc 0, final refinement named"
    fi
fi
exit $FAIL ) || FAIL=1
( FAIL=0
if [ -f "$COSHADE_DIR/ran" ]; then
    load_gate_env || exit 1
    RUNDIR=$(dirname "$(find "$COSHADE_DIR/out" -name results.h5 | head -1)")
    python3 test_coshade_run.py "$COSHADE_DIR/run.log" "$RUNDIR" || FAIL=1
    # The roulette pair of inputs/coshade_bbob_validate.xml (<local_solvers>
    # dhc, nlopt.SBPLX) as the parser stores it, in results.h5 and results.json;
    # and the run held to the manifest (evaluation-bounded: no --maxtime).
    python3 check_output_manifest.py "$RUNDIR" --version head --method coshade --nproc 3 \
        --detail 1 --hdf5 1 --json 1 --logfile 1 --verbose 1 --local-solvers "dhc,nlopt.SBPLX" || FAIL=1
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1cd. COSHADE SUITE RUN  (n_run 2 over the 24 noiseless functions:"
echo "     re-entrancy of the collective phase, the dispatch statics and the"
echo "     telemetry store)  [needs the CORE binary; ~3 minutes]"
echo "==================================================================="
# Block 1cc runs ONE solve. Everything the method keeps in static C state (the
# block-dispatch plan, the telemetry rows) and every per-solve MPI buffer is
# only tested by a SECOND solve in the same process, which is what a suite with
# <n_run> 2 gives: 24 functions x 2 = 48 solves. The first attempt at this run
# found that an empty <solver> was tokenised to NULL by structure_paralleltestbed.c
# and killed solve 2 with SIGSEGV -- the input is the reproducer of that defect.
# The binary: pick_mpi_bin, as in block 1cc.
SUITE_DIR=$(mktemp -d)
( FAIL=0; load_binary_env || exit 1
CD_BIN=$(pick_mpi_bin)
echo "binary: $CD_BIN"
if [ ! -x "$CD_BIN" ]; then echo "SKIP: $CD_BIN not built"
elif ! command -v mpirun >/dev/null 2>&1; then echo "SKIP: mpirun is not on PATH"
else
    ( cd .. && mpirun -np 3 --oversubscribe "$CD_BIN" \
          inputs/coshade_bbob_suite_validate.xml "$SUITE_DIR/out" ) > "$SUITE_DIR/run.log" 2>&1
    rc=$?
    if [ "$rc" -ne 0 ]; then
        echo "FAIL: the coshade suite run came back rc=$rc"; tail -20 "$SUITE_DIR/run.log" | sed 's/^/      /'; FAIL=1
    else
        : > "$SUITE_DIR/ran"
    fi
fi
exit $FAIL ) || FAIL=1
( FAIL=0
if [ -f "$SUITE_DIR/ran" ]; then
    load_gate_env || exit 1
    python3 test_coshade_suite.py "$SUITE_DIR/run.log" "$SUITE_DIR/out" 48 || FAIL=1
    # <n_run> 2 over 24 functions: 48 run directories held to the manifest.
    python3 check_output_manifest.py "$SUITE_DIR/out" --suite --version head --method coshade --nproc 3 \
        --detail 1 --hdf5 1 --json 1 --logfile 1 --verbose 1 --maxtime 2 \
        --local-solvers "dhc,nlopt.SBPLX" || FAIL=1
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1me. saCeSS AND COSHADE SPEND <maxevaluation> IN TOTAL  (the CORE"
echo "     binary at 2, 3 and 4 ranks, evaluation-bound)  [~1 minute]"
echo "==================================================================="
# Block 1bt holds the count exchange and the bound inside an iteration on a
# test harness; this block holds what they are for, on the real binary: an
# evaluation-bound saCeSS or COSHADE run spends at least <maxevaluation>
# evaluations in total over its ranks, and not much more. The input is
# validation/manifest/make_input.sh's (BBOB f15 dim 10, seed 12345, <maxtime>
# 1e12, <vtr> -1e30, so evaluations are the only stop), with <maxevaluation>
# E = 3000 and <evalmax> 300, written in this block's temporary directory. For
# every run, at np 2, 3 and 4 (W = np - 1 workers):
#   * rc 0, and a worker said on stderr (HPCOPT_BUDGET_DEBUG=1, the count's
#     end-of-solve line) that it stopped the run on evaluations; T, the
#     workers that say so, is 1 to W;
#   * results.json's global.n_eval is the TOTAL EVALUATIONS line of stdout;
#   * E <= n_eval <= E + B, B = E/4 + 10 W + W L + T (L + 1). L is the most
#     evaluations one local search of the run may make: <evalmax> for saCeSS,
#     and for COSHADE the largest local_max_evals its Settings lines print (the
#     profile's factor times the dimension: 10, 100 or 1000 here), if that is
#     more. Once its initial population is in, a worker evaluates only while
#     the run's total as it knows it is below E (ls_budget.c, THE BOUND INSIDE
#     AN ITERATION), so before the final refinement the run spends past E only
#     what the workers evaluated before they heard that E was reached -- E/4 +
#     10 W is a loose ceiling for that, loose because the login node's 4-CPU
#     quota deschedules ranks -- and the local searches already under way (one
#     per worker, at most L each, capped to its share of what was left); each
#     worker that trips the stop then makes the final refinement, at most L + 1
#     evaluations, which the budget does not cap;
#   * the bound's own account, the "; bound:" part of the end-of-solve line:
#     every worker reached open and close (both >= 0); pre, the run's count
#     before the final refinement (the workers' close plus rank 0's open), is
#     E <= pre <= max(E, I) + E/4 + 10 W + W L, with I the initial population
#     (the ranks' open counts), and n_eval - pre <= T (L + 1); no rank says
#     MISMATCH (the gate counted more than the rank evaluated); every worker
#     says "skipped after close 0" (nothing of the final refinement refused);
#     every worker that stopped the run says "trip role crosser" (the role it
#     tripped with: one that heard a lower crosser's flag after its trip ends
#     "role demoted" and is still right), and no other says a trip role; no
#     stopper says "stop seen 1" (the stop probe made it a follower). A
#     binary without the bound prints no such part, and these checks say SKIP;
#   * every rank printed the count's end-of-solve line, and at np 3 and 4 (two
#     workers or more) each worker that stopped the run had heard from the
#     others: for saCeSS, counts of the other workers in its view ("view of
#     the others N (workers M)", M > 0), unless no other worker had a count to
#     send (each sent 0 and evaluated less than its first send interval,
#     (E - I) / (4 W), since its open: a rank the node starved); for COSHADE,
#     whose open seeds every view with every rank's count by an Allgather
#     (M > 0 by construction), counts received point to point ("received R",
#     R > 0), unless the seed alone had reached E ("seed view" >= E).
# The n_eval bound does not tell the run's total from the older per-rank stop
# for COSHADE: its L is 1000 here, so E + B (5761 to 9783) also admits a run in
# which every worker stops on its own count, as master f5f2961's binary does
# (n_eval 3244, 3952 and 4068 at np 2, 3 and 4 in one run, all inside it) and
# as an exchange that delivers nothing would (about W x E). The heard-from
# check is the one that does: master prints no such line, and an exchange that
# delivers nothing leaves M (saCeSS) or R (COSHADE) at 0. For saCeSS (L = 300)
# the bound tells them apart too. At dimension 10 one iteration is small
# against E, so this block barely sees the overshoot the bound inside an
# iteration removes; block 1mh holds that, at high dimension.
# On this input, master f5f2961's binary ended saCeSS anywhere between 0.45 and
# 1.00 of E, always below it (1351 to 2999), and COSHADE between 0.69 and 1.46
# (np 2-4, 2026-11-18: 7 and 6 runs). On 2026-11-19 (np 2-4, 12 runs each),
# 3d44cf7's binary -- the run's total, stopped between iterations only --
# ended saCeSS at 1.00-1.17 of E and COSHADE at 1.03-1.42; with the bound
# inside an iteration saCeSS ends at 1.00-1.09 and COSHADE at 1.00-1.41, its
# count before the final refinement at 1.00-1.14 of E (the rest is the
# refinement of a worker whose local_max_evals is 1000).
# The binary: pick_mpi_bin.
ME_DIR=$(mktemp -d)
ME_E=3000
ME_EVALMAX=300
( FAIL=0; load_binary_env || exit 1
ME_BIN=$(pick_mpi_bin)
echo "binary: $ME_BIN"
if [ ! -x "$ME_BIN" ]; then echo "SKIP: $ME_BIN not built"
elif ! command -v mpirun >/dev/null 2>&1; then echo "SKIP: mpirun is not on PATH"
else
    for m in saCeSS coshade; do
        if [ "$m" = coshade ]; then pair="dhc,nlopt.SBPLX"; else pair="-"; fi
        bash manifest/make_input.sh "$m" 1e12 "$ME_E" -1e30 0 0 0 1 0 10 15 "$pair" \
            | sed -e "s#<evalmax> 10000 </evalmax>#<evalmax> $ME_EVALMAX </evalmax>#" > "$ME_DIR/$m.xml"
        if ! grep -q "<evalmax> $ME_EVALMAX </evalmax>" "$ME_DIR/$m.xml"; then
            echo "FAIL: make_input.sh no longer writes <evalmax> 10000 for the sed to replace"; FAIL=1; continue
        fi
        for np in 2 3 4; do
            d="$ME_DIR/$m.np$np"
            for try in 1 2; do
                # < /dev/null: mpirun forwards stdin to rank 0.
                ( cd .. && timeout 240 mpirun -np $np --oversubscribe -x HPCOPT_BUDGET_DEBUG=1 \
                      "$ME_BIN" "$ME_DIR/$m.xml" "$d.out" ) < /dev/null > "$d.log" 2> "$d.err"
                rc=$?
                # A rank that dies inside MPI_Init never ran the method: on a
                # loaded login node Open MPI's PMIx client fails now and then
                # ("OPAL ERROR: Unreachable in file pmix3x_client.c", seen in
                # block 1cc as well). Such a launch is made once more, and
                # said; any other failure, or a second one, is a FAIL. The
                # cause was the session directory on Lustre (TMPDIR); since
                # 2026-11-25 the suite moves it to node-local disk (top of this
                # script, block 1ms), and this second launch stays as a fallback.
                if [ "$rc" -ne 0 ] && [ "$try" = 1 ] && \
                   grep -a -q 'before MPI_INIT completed\|An error occurred in MPI_Init' "$d.err" "$d.log"; then
                    echo "note: $m at np $np died in MPI_Init (rc=$rc); launched once more. First lines:"
                    grep -a -h -m 2 'OPAL ERROR\|before MPI_INIT completed' "$d.err" "$d.log" | cut -c1-160 | sed 's/^/      /'
                    for x in log err out; do [ -e "$d.$x" ] && mv "$d.$x" "$d.try1.$x"; done
                    continue
                fi
                break
            done
            echo "$m $np $rc" >> "$ME_DIR/runs.txt"
            if [ "$rc" -ne 0 ]; then
                # Where it died: the first error lines (an MPI_Init failure is
                # at the top), then the tails.
                echo "FAIL: $m at np $np came back rc=$rc"
                grep -a -h -i -m 8 'error\|abort\|signal\|killed\|MPI_Init' "$d.log" "$d.err" | cut -c1-200 | sed 's/^/      /'
                tail -10 "$d.log" | sed 's/^/      /'; tail -5 "$d.err" | sed 's/^/      /'; FAIL=1
            fi
        done
    done
fi
exit $FAIL ) || FAIL=1
( FAIL=0
if [ -f "$ME_DIR/runs.txt" ]; then
    load_gate_env || exit 1
    python3 - "$ME_DIR" "$ME_E" "$ME_EVALMAX" <<'PYEOF' || FAIL=1
import glob, json, os, re, sys
d, E, evalmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
bad = 0
# The count's end-of-solve line of every rank (ls_budget.c,
# budget_count_end_solve): what each sent and received, how much of its view of
# the others came from the other workers, whether it stopped the run, and the
# bound's own account after "; bound:" (absent from a binary without it).
END = re.compile(r"budget count: rank (\d+) sent (\d+), received (\d+), .*?"
                 r"view of the others (-?\d+) \(workers (-?\d+)\).*?"
                 r"stopped the run on evaluations: (yes|no)(.*)$")
BOUND = re.compile(r"; bound: open (-?\d+), close (-?\d+), admitted (-?\d+), refused (-?\d+), "
                   r"skipped after close (-?\d+), .*?seed view (-?\d+), stop seen (-?\d+), "
                   r"role (\w+), trip role ([\w-]+)(, MISMATCH)?")
for line in open(os.path.join(d, "runs.txt")):
    m, np_, rc = line.split()
    np_, rc = int(np_), int(rc)
    if rc != 0:
        continue                      # said by the run above
    base = os.path.join(d, "%s.np%d" % (m, np_))
    log = open(base + ".log", errors="replace").read()
    err = open(base + ".err", errors="replace").read()
    js = glob.glob(os.path.join(base + ".out", "results.json")) + \
         glob.glob(os.path.join(base + ".out", "*", "results.json"))
    tot = re.findall(r"TOTAL EVALUATIONS\s*:\s*(\d+)", log)
    caps = [int(c) for c in re.findall(r"\] Settings: .*local_max_evals=(\d+)", log)]
    what = "%s at np %d" % (m, np_)
    W = np_ - 1
    ends = {}
    for l in err.splitlines():
        mm = END.search(l)
        if not mm:
            continue
        e = {"sent": int(mm.group(2)), "recv": int(mm.group(3)), "wk": int(mm.group(5)),
             "stop": mm.group(6) == "yes", "bound": None}
        bm = BOUND.search(mm.group(7))
        if bm:
            e["bound"] = {"open": int(bm.group(1)), "close": int(bm.group(2)),
                          "admitted": int(bm.group(3)), "refused": int(bm.group(4)),
                          "after": int(bm.group(5)), "seed": int(bm.group(6)),
                          "seen": int(bm.group(7)), "role": bm.group(8), "trip": bm.group(9),
                          "mismatch": bm.group(10) is not None}
        ends[int(mm.group(1))] = e
    stoppers = [r for r in sorted(ends) if r >= 1 and ends[r]["stop"]]
    T = len(stoppers)
    nb = sum(1 for e in ends.values() if e["bound"] is not None)
    if len(ends) != np_:
        print("FAIL: %s: %d of %d ranks printed the count's end-of-solve line "
              "('view of the others N (workers M)')" % (what, len(ends), np_))
        bad = 1
    elif 0 < nb < np_:
        print("FAIL: %s: %d of %d ranks printed the '; bound:' part of the end-of-solve line"
              % (what, nb, np_))
        bad = 1
    elif np_ >= 3 and stoppers:
        # Heard from the others. saCeSS: counts of the other workers in the
        # view. COSHADE: its open seeds every view by an Allgather, so the
        # workers' part of the view is never 0 there; what only the exchange
        # can deliver is a count received point to point -- unless the seed
        # alone reached E, and then nothing is sent at all.
        # A saCeSS worker sends its count once it has evaluated a send
        # interval, (E - view) / (4 W), since it last did: a worker that the
        # login node's CPU quota starves can end the run below its first one
        # and have sent nothing, and then there was nothing to deliver (seen
        # once at np 3, 2026-11-19: the other worker's gate had admitted 17
        # evaluations, the stopper about 2900). That is no delivery failure,
        # and it is told apart by the bound's fields: every other worker sent
        # 0 counts and evaluated less than (E - I) / (4 W) since its open.
        # COSHADE's workers send by the same rule, so the same holds there:
        # on a login session limited to one core, np 3 oversubscribes it, and
        # a COSHADE worker can be held off the CPU from its open to the end
        # of the run (seen 3 times in 6 runs at np 3, 2026-12-10: the other
        # worker's open and close were equal, 0 evaluations and 0 counts
        # sent, the stopper's received 0). A peer that evaluated a send
        # interval or sent a count still makes received 0 a FAIL.
        starved = ""
        if m == "coshade" and nb == np_:
            deaf = [r for r in stoppers if ends[r]["recv"] <= 0 and ends[r]["bound"]["seed"] < E]
            how = "received %s, seed view %s" % (",".join(str(ends[r]["recv"]) for r in stoppers),
                                                 ",".join(str(ends[r]["bound"]["seed"]) for r in stoppers))
        else:
            deaf = [r for r in stoppers if ends[r]["wk"] <= 0]
            how = "view of the other workers %s" % ",".join(str(ends[r]["wk"]) for r in stoppers)
        if deaf and nb == np_:
            I0 = sum(max(0, e["bound"]["open"]) for e in ends.values())
            first = (E - I0) // (4 * W)
            quiet = lambda r: all(ends[j]["sent"] == 0 and
                                  0 <= ends[j]["bound"]["close"] - ends[j]["bound"]["open"] < first
                                  for j in range(1, np_) if j != r)
            starved = "; ".join("rank %d heard no other worker and none had a count to send "
                                "(evaluated since open %s, sent %s; first send interval "
                                "(E - I) / (4 W) = %d)"
                                % (r, ",".join(str(ends[j]["bound"]["close"] - ends[j]["bound"]["open"])
                                               for j in range(1, np_) if j != r),
                                   ",".join(str(ends[j]["sent"]) for j in range(1, np_) if j != r),
                                   first)
                                for r in deaf if quiet(r))
            deaf = [r for r in deaf if not quiet(r)]
        if deaf:
            print("FAIL: %s: rank %s stopped the run on evaluations without a count from any "
                  "other worker (%s): the exchange delivered nothing"
                  % (what, ",".join(map(str, deaf)), how))
            for l in err.splitlines():
                if "budget count" in l:
                    print("      " + l[:400])
            bad = 1
        elif starved:
            print("ok  : %s: %s" % (what, starved))
        else:
            print("ok  : %s: the workers that stopped the run had heard from the others "
                  "(%s; counts sent by the workers %d, received %d)"
                  % (what, how, sum(v["sent"] for k, v in ends.items() if k >= 1),
                     sum(v["recv"] for k, v in ends.items() if k >= 1)))
    if m == "coshade" and not caps:
        print("FAIL: %s: no Settings line with local_max_evals in stdout" % what)
        bad = 1
        continue
    L = max([evalmax] + caps)
    B = E // 4 + 10 * W + W * L + T * (L + 1)
    if not js or not tot:
        print("FAIL: %s: no results.json (%d) or no TOTAL EVALUATIONS line (%d)" % (what, len(js), len(tot)))
        bad = 1
        continue
    n = json.load(open(js[0]))["global"]["n_eval"]
    if int(tot[0]) != n:
        print("FAIL: %s: results.json global.n_eval %d is not stdout's TOTAL EVALUATIONS %s" % (what, n, tot[0]))
        bad = 1
    if not stoppers:
        print("FAIL: %s: no worker says it stopped the run on evaluations" % what)
        for l in err.splitlines():
            if "budget count" in l:
                print("      " + l[:200])
        bad = 1
    elif T > W:
        print("FAIL: %s: %d workers say they stopped the run, more than W = %d" % (what, T, W))
        bad = 1
    if not (E <= n <= E + B):
        print("FAIL: %s: n_eval %d is not in [E, E + B] = [%d, %d] "
              "(B = E/4 %d + 10 W %d + W %d x L %d + T %d x (L + 1))"
              % (what, n, E, E + B, E // 4, 10 * W, W, L, T))
        bad = 1
    else:
        print("ok  : %s: n_eval %d = TOTAL EVALUATIONS, %d <= %d <= %d "
              "(B = E/4 %d + 10 W %d + W %d x L %d + T %d x (L + 1) = %d; n_eval/E %.3f), "
              "stopped on evaluations by rank %s"
              % (what, n, E, n, E + B, E // 4, 10 * W, W, L, T, B, n / E,
                 ",".join(map(str, stoppers))))
    if len(ends) != np_ or 0 < nb < np_:
        continue                      # said above
    if nb == 0:
        print("SKIP: %s: no '; bound:' part in the end-of-solve lines (a binary without the bound "
              "inside an iteration): open, close, pre, MISMATCH, skipped after close and the "
              "stoppers' roles are not checked" % what)
        continue
    bd = dict((r, ends[r]["bound"]) for r in ends)
    wk = range(1, np_)
    msgs = []
    if any(bd[r]["open"] < 0 or bd[r]["close"] < 0 for r in wk):
        msgs.append("a worker never reached the bound's open or close (open %s, close %s)"
                    % (",".join(str(bd[r]["open"]) for r in wk), ",".join(str(bd[r]["close"]) for r in wk)))
    I = sum(max(0, bd[r]["open"]) for r in bd)
    pre = sum(bd[r]["close"] for r in wk) + max(0, bd[0]["open"])
    hi = max(E, I) + E // 4 + 10 * W + W * L
    if not (E <= pre <= hi):
        msgs.append("pre %d (the workers' close + rank 0's open) is not in [E, max(E, I) + E/4 + "
                    "10 W + W L] = [%d, %d] (I %d)" % (pre, E, hi, I))
    if n - pre > T * (L + 1):
        msgs.append("n_eval - pre = %d is more than T (L + 1) = %d: more than the final "
                    "refinement(s) after close" % (n - pre, T * (L + 1)))
    if any(bd[r]["mismatch"] for r in bd):
        msgs.append("MISMATCH on rank(s) %s: the gate counted more evaluations than the rank made"
                    % ",".join(str(r) for r in sorted(bd) if bd[r]["mismatch"]))
    if any(bd[r]["after"] != 0 for r in wk):
        msgs.append("evaluations refused after close (skipped after close %s): the final "
                    "refinement was cut" % ",".join(str(bd[r]["after"]) for r in wk))
    # The role a stopper TRIPPED with (latched by its final count): the role at
    # the end of the solve can be "demoted" when a lower crosser's flag arrived
    # after the trip (seen once in 84 runs at np 12).
    notx = [r for r in stoppers if bd[r]["trip"] != "crosser"]
    if notx:
        msgs.append("rank(s) %s stopped the run without being a crosser at the trip (trip role %s, "
                    "role %s)" % (",".join(map(str, notx)), ",".join(bd[r]["trip"] for r in notx),
                                  ",".join(bd[r]["role"] for r in notx)))
    ghost = [r for r in wk if r not in stoppers and bd[r]["trip"] != "-"]
    if ghost:
        msgs.append("rank(s) %s say a trip role (%s) without having stopped the run"
                    % (",".join(map(str, ghost)), ",".join(bd[r]["trip"] for r in ghost)))
    # A worker the stop probe made a follower (a peer had stopped the run)
    # does not trip it.
    seen = [r for r in stoppers if bd[r]["seen"] != 0]
    if seen:
        msgs.append("rank(s) %s stopped the run after finding a peer's stop (stop seen %s)"
                    % (",".join(map(str, seen)), ",".join(str(bd[r]["seen"]) for r in seen)))
    for x in msgs:
        print("FAIL: %s: %s" % (what, x))
        bad = 1
    if not msgs:
        print("ok  : %s: the bound: pre %d (I %d) in [%d, %d], n_eval - pre %d <= T (L + 1) %d, "
              "no MISMATCH, nothing refused after close, the stoppers tripped as crossers "
              "(admitted %s, refused %s, roles %s, T %d)"
              % (what, pre, I, E, hi, n - pre, T * (L + 1),
                 ",".join(str(bd[r]["admitted"]) for r in wk),
                 ",".join(str(bd[r]["refused"]) for r in wk),
                 ",".join("%s/%s" % (bd[r]["role"], bd[r]["trip"]) for r in wk), T))
sys.exit(bad)
PYEOF
fi
exit $FAIL ) || FAIL=1
rm -rf "$ME_DIR"

echo
echo "==================================================================="
echo " 1mh. THE BUDGET INSIDE AN ITERATION  (saCeSS and COSHADE at high"
echo "     dimension on 4 ranks, against the anytime ledger)  [~1-2 minutes]"
echo "==================================================================="
# Block 1me runs at dimension 10, where one iteration is small against E. The
# overshoot the bound inside an iteration removes (ls_budget.c, THE BOUND
# INSIDE AN ITERATION) shows at high dimension, where one saCeSS iteration or
# one COSHADE generation is a large part of E: on the four inputs below,
# 3d44cf7's binary (the run's total, stopped between iterations only) spent
# 5772, 3246, 31869 and 7300 (once 17200) evaluations. This block runs them on
# 4 ranks (W = 3) with OMP_NUM_THREADS=1, HPCOPT_BUDGET_DEBUG=1 and
# HPCOPT_ANYTIME_ALL=1. The inputs are validation/manifest/make_bound_input.sh's,
# the evidence inputs of that overshoot (2026-11-18):
#   A  saCeSS, BBOB f4 dim 300, <ndiverse> 100, dhc <evalmax> 200, seed 102, E 3000;
#   B  the same with E 300, below its initial population (I = 315, 3 x 105);
#   C  COSHADE, BBOB f3 dim 200, roulette dhc,nlopt.SBPLX, seed 4711, E 5000
#      (NP0 = 3600);
#   D  the same at dim 100 with E 1000, below NP0 = 1800.
# What a run spent is read from a ledger independent of the gate's own account:
# HPCOPT_ANYTIME_ALL=1 writes every counted evaluation of each rank, with the
# site it came from, to anytime_all_id<N>.csv (docs/output_formats.md, "The
# anytime record"). A refused evaluation is not counted, so it is not a row.
# The refiners are the ranks that print "Final local refinement with"
# (<iterprint> 1). R_w, a refiner's final refinement, is its last block of
# local-solver rows (sites 2-9), which only the refinement's own re-evaluation
# follows (site 1, made by the record and not counted by the method). G1, the
# global phase, is the site-1 rows of all ranks less one such re-evaluation per
# refiner (a local search's own re-evaluation is in it). pre = rows - (R_w + 1)
# per refiner; S = pre - G1, the local searches before the stop. I, the initial
# population, is the workers' "Initial Pop: NFunEvals" plus, for COSHADE, rank
# 0's rows (its probe and tail rows). Every run must have:
#   * rc 0; results.json's n_eval = TOTAL EVALUATIONS >= E; a ledger that
#     counts 1..rows on every rank and holds TOTAL EVALUATIONS plus one row per
#     refiner;
#   * 1 <= T <= W workers that stopped the run on evaluations; at least one
#     refiner, and 1 <= R_w <= L_w + 1 on each (L_w: <evalmax>; COSHADE, the
#     rank's local_max_evals): the final refinement is never refused;
#   * from the "; bound:" part of the end-of-solve line (SKIP on a binary
#     without it): every worker opened and closed; no MISMATCH; skipped after
#     close 0; the ledger's pre is exactly the gate's (the workers' close plus
#     rank 0's open); the ranks' open counts sum to I (the bound opens right
#     after the initial population); the stoppers tripped as crossers ("trip
#     role crosser"; the end-of-solve role may be "demoted"), and no other
#     worker says a trip role; no stopper says "stop seen 1";
# and, run by run:
#   A  G1 <= max(E, I) + E/4 + 10 W (3780), and some worker refused evaluations;
#   B  G1 <= I + 10 W (345); the gate's own expectation, G1 == I with admitted 0
#      on every worker, is reported, not asserted;
#   C  G1 <= max(E, I) + E/4 + 10 W (6280); every worker opened and refused;
#   D  G1 == I == NP0: the initial population alone exceeds E, so the
#      Allgather at open makes rank 1 the crosser and the others followers:
#      admitted 0 and refused > 0 on every worker, rank 1 the only crosser and
#      the only worker that stopped the run (T == 1).
# These are login-node runs under a 4-CPU per-user quota: the G1 ceilings are
# loose on purpose, and the block prints n_eval, I, G1, S, pre, R_w, T and the
# gate's counters of every run. 3d44cf7's binary fails the G1 check of all four
# runs (2026-11-19: A 5216 > 3780, B 3245 > 345, C 14400 > 6280, D 7200, not
# 1800) and passes the ledger's other checks.
# The binary: pick_mpi_bin, as in block 1me.
MH_DIR=$(mktemp -d)
( FAIL=0; load_binary_env || exit 1
MH_BIN=$(pick_mpi_bin)
echo "binary: $MH_BIN"
if [ ! -x "$MH_BIN" ]; then echo "SKIP: $MH_BIN not built"
elif ! command -v mpirun >/dev/null 2>&1; then echo "SKIP: mpirun is not on PATH"
else
    export OMP_NUM_THREADS=1 HPCOPT_BUDGET_DEBUG=1 HPCOPT_ANYTIME_ALL=1
    #            id method  FUNC DIM  E    SEED NDIVERSE EVALMAX PAIR
    for spec in "A  saCeSS  4    300  3000 102  100      200     -" \
                "B  saCeSS  4    300  300  102  100      200     -" \
                "C  coshade 3    200  5000 4711 default  10000   dhc,nlopt.SBPLX" \
                "D  coshade 3    100  1000 4711 default  10000   dhc,nlopt.SBPLX"; do
        # shellcheck disable=SC2086
        set -- $spec
        id=$1; shift
        d="$MH_DIR/$id"
        if ! bash manifest/make_bound_input.sh "$@" > "$d.xml"; then
            echo "FAIL: make_bound_input.sh $* came back rc != 0"; FAIL=1; continue
        fi
        for try in 1 2; do
            # < /dev/null: mpirun forwards stdin to rank 0.
            ( cd .. && timeout 300 mpirun -np 4 --oversubscribe -x OMP_NUM_THREADS \
                  -x HPCOPT_BUDGET_DEBUG -x HPCOPT_ANYTIME_ALL \
                  "$MH_BIN" "$d.xml" "$d.out" ) < /dev/null > "$d.log" 2> "$d.err"
            rc=$?
            # The PMIx failure inside MPI_Init of a loaded login node: launched
            # once more, as in block 1me.
            if [ "$rc" -ne 0 ] && [ "$try" = 1 ] && \
               grep -a -q 'before MPI_INIT completed\|An error occurred in MPI_Init' "$d.err" "$d.log"; then
                echo "note: run $id died in MPI_Init (rc=$rc); launched once more. First lines:"
                grep -a -h -m 2 'OPAL ERROR\|before MPI_INIT completed' "$d.err" "$d.log" | cut -c1-160 | sed 's/^/      /'
                for x in log err out; do [ -e "$d.$x" ] && mv "$d.$x" "$d.try1.$x"; done
                continue
            fi
            break
        done
        echo "$id $1 $4 $7 $rc" >> "$MH_DIR/runs.txt"
        if [ "$rc" -ne 0 ]; then
            echo "FAIL: run $id ($1 f$2 dim $3, E $4) came back rc=$rc"
            grep -a -h -i -m 8 'error\|abort\|signal\|killed\|MPI_Init' "$d.log" "$d.err" | cut -c1-200 | sed 's/^/      /'
            tail -10 "$d.log" | sed 's/^/      /'; tail -5 "$d.err" | sed 's/^/      /'; FAIL=1
        fi
    done
fi
exit $FAIL ) || FAIL=1
( FAIL=0
if [ -f "$MH_DIR/runs.txt" ]; then
    load_gate_env || exit 1
    python3 - "$MH_DIR" <<'PYEOF' || FAIL=1
import glob, json, os, re, sys
d = sys.argv[1]
NP = 4
W = NP - 1
bad = 0


def fail(what, msg):
    global bad
    print("FAIL: %s: %s" % (what, msg))
    bad = 1


def ok(what, msg):
    print("ok  : %s: %s" % (what, msg))


# The count's end-of-solve line (ls_budget.c, budget_count_end_solve) and its
# "; bound:" part, which a binary without the bound does not print.
END = re.compile(r"budget count: rank (\d+) sent (\d+), received (\d+), .*?"
                 r"view of the others (-?\d+) \(workers (-?\d+)\).*?"
                 r"stopped the run on evaluations: (yes|no)(.*)$")
BOUND = re.compile(r"; bound: open (-?\d+), close (-?\d+), admitted (-?\d+), refused (-?\d+), "
                   r"skipped after close (-?\d+), refreshes (-?\d+), timed (-?\d+), "
                   r"blind checks (-?\d+), in searches (-?\d+), last s (-?\d+), "
                   r"unsent at close (-?\d+), seed view (-?\d+), stop seen (-?\d+), role (\w+), "
                   r"trip role ([\w-]+)(, MISMATCH)?")
KEYS = ("open", "close", "admitted", "refused", "after", "refreshes", "timed", "blind",
        "insearch", "s", "unsent", "seed", "seen")

for line in open(os.path.join(d, "runs.txt")):
    rid, m, E, evalmax, rc = line.split()
    E, evalmax, rc = int(E), int(evalmax), int(rc)
    if rc != 0:
        continue                                   # said by the run above
    what = "run %s (%s, E %d)" % (rid, m, E)
    base = os.path.join(d, rid)
    log = open(base + ".log", errors="replace").read()
    err = open(base + ".err", errors="replace").read()
    js = glob.glob(os.path.join(base + ".out", "results.json")) + \
         glob.glob(os.path.join(base + ".out", "*", "results.json"))
    tot = re.findall(r"TOTAL EVALUATIONS\s*:\s*(\d+)", log)
    if not js or not tot:
        fail(what, "no results.json (%d) or no TOTAL EVALUATIONS line (%d)" % (len(js), len(tot)))
        continue
    n = json.load(open(js[0]))["global"]["n_eval"]
    if int(tot[0]) != n:
        fail(what, "results.json global.n_eval %d is not stdout's TOTAL EVALUATIONS %s" % (n, tot[0]))
        continue

    # --- what the gate says about itself (stderr, HPCOPT_BUDGET_DEBUG=1) ---
    ends = {}
    for l in err.splitlines():
        mm = END.search(l)
        if not mm:
            continue
        r = int(mm.group(1))
        e = {"recv": int(mm.group(3)), "stop": mm.group(6) == "yes", "bound": None}
        bm = BOUND.search(mm.group(7))
        if bm:
            e["bound"] = dict(zip(KEYS, (int(x) for x in bm.groups()[:13])))
            e["bound"]["role"] = bm.group(14)
            e["bound"]["trip"] = bm.group(15)
            e["bound"]["mismatch"] = bm.group(16) is not None
        ends[r] = e
    if sorted(ends) != list(range(NP)):
        fail(what, "ranks %s printed the count's end-of-solve line, not 0-%d" % (sorted(ends), W))
        continue
    stoppers = [r for r in range(1, NP) if ends[r]["stop"]]
    T = len(stoppers)
    nb = sum(1 for r in ends if ends[r]["bound"] is not None)
    if 0 < nb < NP:
        fail(what, "%d of %d ranks printed the '; bound:' part of the end-of-solve line" % (nb, NP))
        continue
    bnd = {r: ends[r]["bound"] for r in ends} if nb == NP else None

    # --- the independent ledger (HPCOPT_ANYTIME_ALL=1): every counted evaluation
    # of each rank, with the site it came from ---
    files = glob.glob(os.path.join(base + ".out", "anytime_all_id*.csv")) + \
            glob.glob(os.path.join(base + ".out", "*", "anytime_all_id*.csv"))
    sites, last = {}, {}
    for p in files:
        r = int(re.search(r"anytime_all_id(\d+)\.csv$", p).group(1))
        rows = [l.rstrip("\n").split(",") for l in open(p)][1:]
        sites[r] = [int(c[4]) for c in rows]
        last[r] = sorted(int(c[1]) for c in rows)
    lost = [r for r in sites if last[r] != list(range(1, len(sites[r]) + 1))]
    if lost:
        fail(what, "the ledger of rank(s) %s does not count 1..rows (a row lost, or two with "
             "one count)" % ",".join(map(str, lost)))
        continue
    if any(r not in sites for r in range(1, NP)):
        fail(what, "no anytime_all_id<N>.csv for worker(s) %s: is HPCOPT_ANYTIME_ALL=1 reaching "
             "the ranks?" % ",".join(str(r) for r in range(1, NP) if r not in sites))
        continue
    for r in range(NP):
        sites.setdefault(r, [])
    refiners = sorted(set(int(x) for x in re.findall(r"\[SLAVE ID=\s*(\d+)\] Final local refinement with", log)))
    rows = sum(len(s) for s in sites.values())
    if rows != n + len(refiners):
        fail(what, "the ledger has %d rows, not TOTAL EVALUATIONS %d + one end-of-refinement "
             "re-evaluation per refiner (%d)" % (rows, n, len(refiners)))
        continue
    # R_w: the refinement's local-solver evaluations, the block of rows from
    # sites 2-9 that only the end-of-refinement re-evaluation (site 1) follows.
    # A refinement that made none leaves an earlier search's block there, with
    # its own re-evaluation and more after it: R_w 0.
    R = {}
    for r in refiners:
        s = sites[r]
        i = len(s) - 1
        while i >= 0 and s[i] == 1:
            i -= 1
        j = i
        while j >= 0 and s[j] != 1:
            j -= 1
        R[r] = (i - j) if (i >= 0 and len(s) - 1 - i == 1) else 0
    G1 = sum(s.count(1) for s in sites.values()) - len(refiners)
    pre = rows - sum(R[r] + 1 for r in refiners)
    S = pre - G1
    # I: the initial population of all ranks, from stdout: every worker's
    # "Initial Pop: NFunEvals:" (iterprint 1) and, for COSHADE, rank 0's rows,
    # which are all initial-population rows (its probe and tail rows).
    inits = dict((int(a), int(b)) for a, b in
                 re.findall(r"\[PROCESSOR ID=\s*(\d+)\] Initial Pop: NFunEvals:\s*(\d+)", log))
    if sorted(inits) != list(range(1, NP)):
        fail(what, "workers %s printed an 'Initial Pop' line, not 1-%d" % (sorted(inits), W))
        continue
    I = sum(inits.values()) + (len(sites[0]) if m == "coshade" else 0)
    if m == "coshade":
        caps = {}
        for a, b in re.findall(r"\[PROCESSOR ID=(\d+)\] Settings: .*local_max_evals=(\d+)", log):
            caps[int(a)] = max(caps.get(int(a), 0), int(b))
        Lw = dict((r, caps.get(r, 0)) for r in range(1, NP))
        if any(v <= 0 for v in Lw.values()):
            fail(what, "no Settings line with local_max_evals for every worker (%s)" % Lw)
            continue
        np0 = re.findall(r"Collective init: .* NP0=(\d+)", log)
    else:
        Lw = dict((r, evalmax) for r in range(1, NP))
    print("      %s: n_eval %d (%.3f E), I %d, G1 %d (%.3f E), S %d, pre %d, R %s, T %d (rank %s), "
          "refiners %s%s"
          % (what, n, n / E, I, G1, G1 / E, S, pre,
             ",".join("%d:%d" % (r, R[r]) for r in refiners) or "-", T,
             ",".join(map(str, stoppers)) or "-", ",".join(map(str, refiners)) or "-",
             "" if bnd is None else "; admitted %s, refused %s, refreshes %s, timed %s, roles %s"
             % tuple(",".join(str(bnd[r][k]) for r in range(1, NP))
                     for k in ("admitted", "refused", "refreshes", "timed", "role"))))

    # --- the checks every run makes ---
    if not (1 <= T <= W):
        fail(what, "%d workers say they stopped the run on evaluations, not 1 to W = %d" % (T, W))
    if not refiners:
        fail(what, "no rank printed 'Final local refinement with': the run that stopped on "
             "evaluations made no final refinement")
    else:
        badR = [r for r in refiners if not (1 <= R[r] <= Lw[r] + 1)]
        if badR:
            fail(what, "final refinement outside [1, L_w + 1]: %s (the refinement is never "
                 "refused, and capped at its <evalmax> / local_max_evals only)"
                 % ", ".join("rank %d R_w %d L_w %d" % (r, R[r], Lw[r]) for r in badR))
        else:
            ok(what, "every refiner made its final refinement, 1 <= R_w <= L_w + 1 (%s)"
               % ", ".join("rank %d: %d <= %d" % (r, R[r], Lw[r] + 1) for r in refiners))
    if E > n:
        fail(what, "n_eval %d is below E %d" % (n, E))
    if bnd is None:
        print("SKIP: %s: no '; bound:' part in the end-of-solve lines (a binary without the "
              "bound inside an iteration): its fields are not checked, the ledger is" % what)
    else:
        wk = range(1, NP)
        dpre = sum(bnd[r]["close"] for r in wk) + max(0, bnd[0]["open"])
        msgs = []
        if any(bnd[r]["open"] < 0 or bnd[r]["close"] < 0 for r in wk):
            msgs.append("a worker never reached open or close (open %s, close %s)"
                        % (",".join(str(bnd[r]["open"]) for r in wk),
                           ",".join(str(bnd[r]["close"]) for r in wk)))
        if any(bnd[r]["mismatch"] for r in range(NP)):
            msgs.append("MISMATCH on rank(s) %s: the gate counted more than the rank evaluated"
                        % ",".join(str(r) for r in range(NP) if bnd[r]["mismatch"]))
        if any(bnd[r]["after"] != 0 for r in wk):
            msgs.append("evaluations refused after close (skipped after close %s): the final "
                        "refinement was cut" % ",".join(str(bnd[r]["after"]) for r in wk))
        if dpre != pre:
            msgs.append("the ledger's pre %d (rows - R_w - 1 per refiner) is not the gate's pre "
                        "%d (the workers' close + rank 0's open)" % (pre, dpre))
        if sum(max(0, bnd[r]["open"]) for r in range(NP)) != I:
            msgs.append("the ranks' open counts sum to %d, not the initial population %d: the "
                        "bound did not open right after it"
                        % (sum(max(0, bnd[r]["open"]) for r in range(NP)), I))
        notx = [r for r in stoppers if bnd[r]["trip"] != "crosser"]
        if notx:
            msgs.append("rank(s) %s stopped the run without being a crosser at the trip (trip role "
                        "%s, role %s)" % (",".join(map(str, notx)), ",".join(bnd[r]["trip"] for r in notx),
                                          ",".join(bnd[r]["role"] for r in notx)))
        ghost = [r for r in wk if r not in stoppers and bnd[r]["trip"] != "-"]
        if ghost:
            msgs.append("rank(s) %s say a trip role (%s) without having stopped the run"
                        % (",".join(map(str, ghost)), ",".join(bnd[r]["trip"] for r in ghost)))
        seen = [r for r in stoppers if bnd[r]["seen"] != 0]
        if seen:
            msgs.append("rank(s) %s stopped the run after finding a peer's stop (stop seen %s)"
                        % (",".join(map(str, seen)), ",".join(str(bnd[r]["seen"]) for r in seen)))
        for x in msgs:
            fail(what, x)
        if not msgs:
            ok(what, "the bound's fields: every worker opened and closed, no MISMATCH, nothing "
               "refused after close, ledger pre = gate pre = %d, the opens sum to I = %d, the "
               "stoppers tripped as crossers" % (pre, I))

    # --- the checks of each run ---
    if rid in ("A", "C"):
        lim = max(E, I) + E // 4 + 10 * W
        if G1 <= lim:
            ok(what, "G1 %d <= max(E, I) + E/4 + 10W = %d (the global phase stops at the budget)" % (G1, lim))
        else:
            fail(what, "G1 %d > max(E, I) + E/4 + 10W = %d: the global phase ran past the budget "
                 "(n_eval %d, I %d)" % (G1, lim, n, I))
    if rid == "A" and bnd is not None:
        if any(bnd[r]["refused"] > 0 for r in range(1, NP)):
            ok(what, "the gate refused evaluations on worker(s) %s"
               % ",".join(str(r) for r in range(1, NP) if bnd[r]["refused"] > 0))
        else:
            fail(what, "no worker refused an evaluation: the gate never acted")
    if rid == "B":
        lim = I + 10 * W
        if G1 <= lim:
            ok(what, "G1 %d <= I + 10W = %d (I = %d >= E: nothing past the initial population; "
               "G1 == I %s)" % (G1, lim, I, "yes" if G1 == I else "no"))
        else:
            fail(what, "G1 %d > I + 10W = %d with I = %d >= E" % (G1, lim, I))
    if rid == "C" and bnd is not None:
        nr = [r for r in range(1, NP) if bnd[r]["open"] < 0 or bnd[r]["refused"] <= 0]
        if nr:
            fail(what, "worker(s) %s did not open or refused nothing (open %s, refused %s)"
                 % (",".join(map(str, nr)), ",".join(str(bnd[r]["open"]) for r in range(1, NP)),
                    ",".join(str(bnd[r]["refused"]) for r in range(1, NP))))
        else:
            ok(what, "every worker opened and refused evaluations")
    if rid == "D":
        if not np0:
            fail(what, "no 'Collective init: ... NP0=' line")
        elif G1 == I == int(np0[0]):
            ok(what, "G1 = I = NP0 = %d: no evaluation past the initial population" % G1)
        else:
            fail(what, "G1 %d, I %d, NP0 %s: not all equal, so evaluations were admitted past "
                 "an initial population that alone exceeds E" % (G1, I, np0[0]))
        if T == 1 and stoppers == [1]:
            ok(what, "T = 1: rank 1 alone stopped the run on evaluations")
        else:
            fail(what, "stoppers %s, not exactly rank 1 (the Allgather at open decides it)" % stoppers)
        if bnd is not None:
            xs = [r for r in range(1, NP) if bnd[r]["role"] == "crosser"]
            nz = [r for r in range(1, NP) if bnd[r]["admitted"] != 0 or bnd[r]["refused"] <= 0]
            if xs == [1] and not nz:
                ok(what, "admitted 0 and refused > 0 on every worker, rank 1 the only crosser")
            else:
                fail(what, "crossers %s (want [1]); admitted %s, refused %s (want 0 and > 0)"
                     % (xs, ",".join(str(bnd[r]["admitted"]) for r in range(1, NP)),
                        ",".join(str(bnd[r]["refused"]) for r in range(1, NP))))
sys.exit(bad)
PYEOF
fi
exit $FAIL ) || FAIL=1
rm -rf "$MH_DIR"

echo
echo "==================================================================="
echo " 1x. RESULTS PARITY  (results.json against results.h5, field by field)"
echo "==================================================================="
# Phase 5 added a second single-file format, and the claim it makes is not "the
# JSON is useful" but "the JSON carries exactly what the HDF5 carries". Block 1w
# checks a handful of named fields of that claim; this block checks ALL of it --
# every root attribute, every /global dataset, every /worker_N attribute and
# dataset, every CSV column value by value, and the /log text -- by inventorying
# both files and striking every item off as it is compared. Whatever is left
# over is reported as only-in-json / only-in-h5, so a dataset added to one
# format and forgotten in the other surfaces here without anyone editing a list
# of names.
#
# TWO STEPS, and the first is the one that gives the second its meaning. A
# comparator that answers "0 mismatches" for every input is green forever and
# worth nothing, so test_compare_json_h5.py builds a tiny HDF5 file with h5py
# and its JSON twin from ONE document, mutates one field at a time, and checks
# that the comparator says what it has to say about each -- including the plan's
# RED case, a twin with a single deliberate mismatch, which has to come back
# with exactly one mismatch and exit code 1.
#
# It needs h5py and nothing else, so it runs whether or not block 1w got as far
# as a run; the comparison of the real files runs on 1w's output, which is why
# $MERGED_DIR is removed after this block and not before it.
( FAIL=0; load_gate_env || exit 1
python3 test_compare_json_h5.py || FAIL=1
if [ -f "$MERGED_DIR/ran" ]; then
    echo
    python3 compare_json_h5.py "$MERGED_DIR" || FAIL=1
    # The 24-function sweep of block 1w, held to the manifest: the p<fn>/run<NN>
    # layout, every CSV and logfile line, and no maxtime row on any of the 24
    # time-bounded runs (<maxtime> 1). stdout is not checked: run.log is 2>&1.
    python3 check_output_manifest.py "$MERGED_DIR/out" --suite --version head --method saCeSS --nproc 3 \
        --detail 1 --hdf5 1 --json 1 --logfile 1 --verbose 1 --maxtime 1 || FAIL=1
else
    echo
    echo "SKIP: block 1w produced no run, so there is no real pair to compare"
fi
exit $FAIL ) || FAIL=1
rm -rf "$MERGED_DIR"

echo
echo "==================================================================="
echo " 1y. OUTPUT LINES AND THE DETAIL-FILE DROP  (printsolution_, -Wformat,"
echo "     output_drop_detail_files)"
echo "==================================================================="
# Three things the run-level blocks above cannot see.
#
# (a) THE COMPILER. A format string and its arguments are checked by exactly one
#     tool, and output.c had never been compiled clean under -Wformat, so a new
#     mismatch there had nothing to stand out against. printsolution_ printed
#     every XSOLUTION coordinate with ONE "%0.15f" and TWO arguments, the rank
#     and the coordinate; on the x86-64 SysV ABI that reads correctly by
#     accident, because integers and doubles travel in separate register files,
#     and the logfile line has always looked right on this machine. The RED for
#     that defect is therefore the compiler and not the output, which is what
#     this step is: the whole unit, with -Werror=format -Werror=format-extra-args.
#
# (b) THE LINE ITSELF, so that a "fix" which dropped the wrong argument, or
#     added a %d to consume the rank, cannot pass (a) and go unnoticed. The REAL
#     printsolution_ is driven through a hand-built experiment_total and the
#     logfile it writes is read back here.
#
# (c) THE DROP. output_drop_detail_files decides, from nothing but the files on
#     disk, whether the CSVs a run produced are now redundant -- and it deletes
#     them. The run directory the library picks cannot be predicted from a job
#     script, so decoys cannot be planted in it beforehand, and the "merge
#     failed" case cannot be produced by a real run at all. It is exercised
#     directly. Until task 5.4 this test could not live here: the function was
#     in output_hdf5.c, which only compiles against the embedded HDF5 1.8.12
#     headers. In src/output/output_files.c it needs no header at all.
( FAIL=0; load_gate_env || exit 1
OUTD=$(mktemp -d)
OINC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../benchmarks/python -I../benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/include"

echo "(a) src/output/output.c under -Wformat -Werror=format -Werror=format-extra-args"
if gcc -fsyntax-only -Wformat -Werror=format -Werror=format-extra-args \
       $OINC ../src/output/output.c 2>"$OUTD/fmt.log"; then
    echo "ok  : no format/argument mismatch in the output unit"
else
    echo "FAIL: output.c has a format string that disagrees with its arguments"
    grep "error:" "$OUTD/fmt.log" | head -10
    FAIL=1
fi

echo
echo "(b) the lines output.c writes: SOLUTION / XSOLUTION, and the ADAPTING"
echo "    THREAD line with the five DE parameters the Fortran has always passed"
# --unresolved-symbols=ignore-all on purpose: output.c reaches HDF5, JSON, the
# benchmarks and MPI, none of which this entry point calls, and a test that had
# to link all of that would be a build and not a unit test. -no-pie because the
# ignored symbols must not become PLT entries.
if gcc -O0 -no-pie -o "$OUTD/tps" test_printsolution.c ../src/output/output.c \
       $OINC -lm -Wl,--unresolved-symbols=ignore-all 2>"$OUTD/tps.log"; then
    if "$OUTD/tps" "$OUTD" > "$OUTD/tps.out"; then
        python3 - "$OUTD/tps.out" <<'PYSOL' || FAIL=1
import sys

fails = []
def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        fails.append(what)

text = open(sys.argv[1]).read()
sol_part, marker, adapt_part = text.partition("=== ADAPTATION ===\n")
adapt_part, mmarker, master_part = adapt_part.partition("=== MASTER ADAPTATION ===\n")
lines = [l for l in sol_part.splitlines() if l.strip()]
ok(len(lines) == 2, "two lines: SOLUTION and XSOLUTION (got %d)" % len(lines))
if len(lines) != 2:
    sys.exit(1)

sol, xsol = lines
ok(sol.startswith("SOLUTION[7] - fx = "),
   "SOLUTION carries the rank it was given, in brackets")
ok(float(sol.split("=")[-1]) == -4.0625, "SOLUTION carries fbest")

ok(xsol.startswith("XSOLUTION "), "the vector line is labelled XSOLUTION")
body = xsol[len("XSOLUTION "):]
vals = [float(v) for v in body.split(",")]
ok(len(vals) == 3, "dim numbers and no more (got %d)" % len(vals))
ok(vals == [1.5, -2.25, 0.125],
   "the numbers are the vector, in order -- not the rank, not a mix")

# printadaptation_ with all TEN arguments the Fortran call site passes. The
# definition took five; the five it dropped are the DE parameters an adaptation
# had just swapped in, and they never reached the log.
ok(bool(marker), "the test emitted the adaptation section")
alines = [l for l in adapt_part.splitlines() if l.strip()]
ok(len(alines) == 1, "printadaptation_ wrote one line (got %d)" % len(alines))
if len(alines) == 1:
    a = alines[0]
    ok(a.lstrip().startswith("ID[1] - ADAPTING THREAD"),
       "the adaptation line carries the rank it was given")
    for what, txt in (("the balance", "new balance 0.750000"),
                      ("the refset size", "new size of refset 13"),
                      ("the counter", "new ncounter 4")):
        ok(txt in a, "the adaptation line still carries %s (%s)" % (what, txt))
    for name, val in (("gsolver", "2"), ("size_dim_de", "11"),
                      ("de_f", "0.625"), ("de_cr", "0.9375"), ("mt_str", "3")):
        ok("%s=%s" % (name, val) in a,
           "the adaptation line carries %s=%s -- the argument the definition dropped"
           % (name, val))

# The two master printers 11d7242 changed with it: printadaptationmaster_
# (accepted and rejected) and printdesadaptationmaster_. No run of the gate
# reaches them -- the saCeSS master does not adapt on BBOB f1 within the
# budgets used -- so they are driven here. Their DE arguments come in another
# order (gsolver, size_dim_de, de_f, de_cr, mt_str), which is what is checked.
ok(bool(mmarker), "the test emitted the master adaptation section")
mlines = [l for l in master_part.splitlines() if l.strip()]
ok(len(mlines) == 3, "the master printers wrote three lines (got %d)" % len(mlines))
if len(mlines) == 3:
    for l, tag in zip(mlines, ("SEND ADAPTING THREAD 2 [RECV>SEND]", "[REJECT]",
                               "SEND (DES)ADAPTING THREAD 2")):
        ok(l.lstrip().startswith("ID[0] - ") and tag in l, "a master line: %s" % tag)
        for name, val in (("gsolver", "2"), ("size_dim_de", "11"), ("de_f", "0.625"),
                          ("de_cr", "0.9375"), ("mt_str", "3")):
            ok("%s=%s" % (name, val) in l, "%s carries %s=%s" % (tag, name, val))
sys.exit(1 if fails else 0)
PYSOL
    else
        echo "FAIL: test_printsolution wrote no logfile"; FAIL=1
    fi
else
    echo "FAIL: test_printsolution.c did not build"
    tail -5 "$OUTD/tps.log"
    FAIL=1
fi

echo
echo "(c) output_drop_detail_files: what it deletes and what it must not"
# In a directory of its own under TMPDIR, which it names ("dir: <path>") and
# removes: test_drop.c used the fixed /tmp/hpcopt_droptest whatever TMPDIR said,
# and every suite run left it on the login node, outside its caller's folders
# (S2, 2026-10-21); only the suite's lock kept two runs of this block from
# emptying each other's files.
if grep -q '"/tmp/' test_drop.c; then
    echo "FAIL: test_drop.c names a path under /tmp instead of taking TMPDIR"; FAIL=1
fi
if gcc -O0 -o "$OUTD/tdrop" test_drop.c ../src/output/output_files.c \
       -I../include/output 2>"$OUTD/tdrop.log"; then
    "$OUTD/tdrop" | tee "$OUTD/tdrop.out"
    if [ "${PIPESTATUS[0]}" -eq 0 ]; then
        echo "ok  : the drop removed its own artifacts and nothing else"
    else
        echo "FAIL: output_drop_detail_files misbehaved (see above)"; FAIL=1
    fi
    TD_DIR=$(sed -n 's/^dir: //p' "$OUTD/tdrop.out")
    case "$TD_DIR" in
        "${TMPDIR:-/tmp}"/hpcopt_droptest.*)
            if [ -e "$TD_DIR" ]; then
                echo "FAIL: test_drop left its directory $TD_DIR behind"; FAIL=1
            else
                echo "ok  : test_drop worked in a directory of its own under TMPDIR and removed it"
            fi ;;
        *)  echo "FAIL: test_drop did not work in a directory of its own under TMPDIR (${TD_DIR:-no 'dir:' line})"
            FAIL=1 ;;
    esac
else
    echo "FAIL: test_drop.c did not build against src/output/output_files.c"
    tail -5 "$OUTD/tdrop.log"
    FAIL=1
fi
rm -rf "$OUTD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1ny. NEGATIVE AND ZERO COSTS IN THE OUTPUT LAYER  (the rows of"
echo "      percentage.m, LS_AUDIT's relative improvement, the convergence"
echo "      plot's scale)"
echo "==================================================================="
# A Gaussian negative log-likelihood with estimated noise parameters
# (PEtab_PL_v4_0_0) is negative at its good points and a VEP cost is exactly 0
# at the parameters that made the data; the output layer was written for costs
# that are positive and nowhere near -1. test_output_negcost.c drives the REAL
# entry points of src/output/output.c through a hand-built experiment_total,
# linked as block 1y links test_printsolution.c (--unresolved-symbols=ignore-all):
# matlab_plot_file_porcentage writes every row of percentage.csv once, in order
# -- a BestFx or a Percentage of exactly -1 is a row, and the last row is not
# written twice; and improvelocalsolver_'s LS_AUDIT row has rel_improv
# (f_in - f_out) / |f_in|, over |f_out| when f_in is exactly 0 (it was 0); and
# bechmark_message's Value To Reach lines read back exactly (%.17g). Then
# the same test built with mpicc -DMPI2, the half of matlab_plot_file only the
# MPI build has: the convergence plot's axes are log only when every value it
# plots is > 0 -- it was when <vtr> > 0 -- so the same data give the same .m
# whatever <vtr> is. No mpirun: nothing here calls MPI.
NY_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../benchmarks/python -I../benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/include"
( FAIL=0; load_gate_env || exit 1
NYD=$(mktemp -d)
if gcc -O0 -no-pie -o "$NYD/tnc" test_output_negcost.c ../src/output/output.c \
       ../src/output/read_a_file_line_by_line.c $NY_INC -lm -Wl,--unresolved-symbols=ignore-all \
       2> "$NYD/build.log"; then
    mkdir -p "$NYD/w"
    "$NYD/tnc" "$NYD/w" || FAIL=1
else
    echo "FAIL: test_output_negcost.c did not build"; tail -5 "$NYD/build.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$NYD"
# The PEtab library's own default target, reported as VTR_default (banner,
# results.h5, results.json; never a stopping target: <vtr> is mandatory): it
# was -DBL_MIN, the smallest POSITIVE double negated, i.e. 0 to every reader.
# -DBL_MAX for the five variants. It reaches a run when
# lib_cell_cycle_petab_bench.so is next rebuilt.
NY_PB=../benchmarks/systemsBiology/lib_cell_cycle_petab/source/benchmarks/systemsBiology/parPE/parpe_benchmarks.c
NY_ALL=$(grep -c 'const double parpe_VTR_default_PL_v[0-9_]* *=' "$NY_PB")
NY_MAX=$(grep -c 'const double parpe_VTR_default_PL_v[0-9_]* *= *-DBL_MAX;' "$NY_PB")
if [ "$NY_ALL" = 5 ] && [ "$NY_MAX" = 5 ]; then
    echo "ok  : parpe_benchmarks.c: the five parpe_VTR_default_PL_* are -DBL_MAX"
else
    echo "FAIL: parpe_benchmarks.c: $NY_MAX of $NY_ALL parpe_VTR_default_PL_* are -DBL_MAX (want 5 of 5)"; FAIL=1
fi
exit $FAIL ) || FAIL=1
( FAIL=0; load_binary_env || exit 1
NYM=$(mktemp -d)
if mpicc -DMPI2 -O0 -no-pie -o "$NYM/tnc_mpi" test_output_negcost.c ../src/output/output.c \
       ../src/output/read_a_file_line_by_line.c $NY_INC -lm -Wl,--unresolved-symbols=ignore-all \
       2> "$NYM/build.log"; then
    mkdir -p "$NYM/w"
    "$NYM/tnc_mpi" "$NYM/w" || FAIL=1
else
    echo "FAIL: test_output_negcost.c did not build with mpicc -DMPI2"; tail -5 "$NYM/build.log" | sed 's/^/      /'
    FAIL=1
fi
rm -rf "$NYM"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1cv. THE CONVERGENCE CSV IS OPENED ONCE A RUN  (printiteration_ and"
echo "      printiterationcess_ keep convergence_id<N>.csv open, every row"
echo "      flushed as it is written, the bytes unchanged)"
echo "==================================================================="
# Every iteration of every method opened <rundir>/convergence_id<N>.csv, sought
# its end and closed it, a row due or not; on Lustre a NIST run did 1.6-11
# times fewer evaluations than with its run directory on node-local scratch
# (finding D of the NIST verification, 2026-10-23). output.c now keeps it open
# (convergence_csv). test_convergence_csv.c drives the real entry points with
# fopen wrapped (-Wl,--wrap=fopen) to count the opens by path, linked as block
# 1ny links test_output_negcost.c: a sequential run of 3000 iterations, the next
# run of a suite in a new directory, an MPI worker's printiterationcess_ rows and
# the saCeSS master's run directory, which cannot be opened as a file -- each
# opened once (or tried once), each file byte for byte the header and the rows
# of the format strings, every row on disk the moment it is written (what a kill
# finds), the VTR latch as before. And the end of the run (review of 2026-11-13):
# plot(), which every rank calls before its root reads every rank's CSV, closes
# the file first (fclose wrapped too) -- on NFS a reader on another node sees a
# writer's last rows only after the writer's close -- and a later row reopens it
# in append mode. FIRST is checked in the plain build, where plot() runs whole:
# no open of the CSV for reading by its .m writer may find the append stream
# still open (a close moved to the end of plot(), after those reads, passed the
# count of closes); the MPI build runs plot() with <output> 0, its .m writer
# needing MPI_Init, so nothing reads the file there. Built plain and with
# mpicc -DMPI2 (the MPI half of initprintfile_). A test binary that fails a
# check, crashes or cannot start is named on a FAIL: line with its exit code.
# The bytes of real runs are block 1or's replay digests.
CV_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../benchmarks/python -I../benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/include"
( FAIL=0; load_gate_env || exit 1
CVD=$(mktemp -d)
if gcc -O0 -no-pie -o "$CVD/tcv" test_convergence_csv.c ../src/output/output.c \
       ../src/output/read_a_file_line_by_line.c $CV_INC -lm -Wl,--wrap=fopen -Wl,--wrap=fclose \
       -Wl,--unresolved-symbols=ignore-all 2> "$CVD/build.log"; then
    mkdir -p "$CVD/w"
    "$CVD/tcv" "$CVD/w"; CVRC=$?
    if [ "$CVRC" -ne 0 ]; then
        echo "FAIL: tcv (test_convergence_csv.c, plain build) exited with code $CVRC$([ "$CVRC" -gt 128 ] && echo " (signal $((CVRC - 128)))")"
        FAIL=1
    fi
else
    echo "FAIL: test_convergence_csv.c did not build"; tail -5 "$CVD/build.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$CVD"
exit $FAIL ) || FAIL=1
( FAIL=0; load_binary_env || exit 1
CVM=$(mktemp -d)
if mpicc -DMPI2 -O0 -no-pie -o "$CVM/tcv_mpi" test_convergence_csv.c ../src/output/output.c \
       ../src/output/read_a_file_line_by_line.c $CV_INC -lm -Wl,--wrap=fopen -Wl,--wrap=fclose \
       -Wl,--unresolved-symbols=ignore-all 2> "$CVM/build.log"; then
    mkdir -p "$CVM/w"
    "$CVM/tcv_mpi" "$CVM/w"; CVRC=$?
    if [ "$CVRC" -ne 0 ]; then
        echo "FAIL: tcv_mpi (test_convergence_csv.c, mpicc -DMPI2 build) exited with code $CVRC$([ "$CVRC" -gt 128 ] && echo " (signal $((CVRC - 128)))")"
        FAIL=1
    fi
else
    echo "FAIL: test_convergence_csv.c did not build with mpicc -DMPI2"; tail -5 "$CVM/build.log" | sed 's/^/      /'
    FAIL=1
fi
rm -rf "$CVM"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1om. OUTPUT MANIFEST  (every file, CSV header and line the nine methods"
echo "     write, per switch, against the declared formats of this tree)"
echo "     [needs the CORE binary; builds a sequential one; ~5 minutes]"
echo "==================================================================="
# The manifest is validation/manifest/: the format strings of src/output/output.c
# (pinned to the source by test_output_manifest.py), the file set each method
# writes under each switch, and the deltas against 2024. This block holds nine
# real runs to it -- the seven MPI methods at 3 ranks and the two sequential ones
# with <verbose>1 (they write no detail file without it) -- each with a different
# combination of <detail_output>, <hdf5_output>, <json_output> and <logfile>, all
# time-bounded at 2 s so that the maxtime row that 8f65fbc used to append would
# be caught. The suite layout and <n_run> 2 are checked in blocks 1x and 1cd,
# whose runs already exist (each MPI solve costs >= 4 s of sleep in
# updateresultsess_, so a sweep here would add minutes for nothing new).
# The sequential binary is built out of tree in this block's temporary
# directory (CMake, gnu-seq, as the cluster guide prescribes), unless
# HPCOPT_SEQ_BIN names one; HPCOPT_MPI_BIN likewise replaces
# ../bin/paralleltestbed_CORE (to hold an older binary to the manifest).
# Each run starts in its own empty directory, with links to lib/ and
# benchmarks/ (the Makefile binary NEEDs ./lib/misqp/gnu/libmisqp.so by a
# relative path), and must leave nothing else in it: an output path resolved
# against the working directory is a defect -- the May-2026 layer's 100-byte
# path buffers once put a gantt CSV named id0.csv into the worktree that way.
# The worktree's git status must not change either.
OM_DIR=$(mktemp -d)
( FAIL=0; load_gate_env || exit 1
python3 test_output_manifest.py || FAIL=1
exit $FAIL ) || FAIL=1
( FAIL=0; load_binary_env || exit 1
WT_ROOT=$(cd .. && pwd)
MPI_BIN=${HPCOPT_MPI_BIN:-$WT_ROOT/bin/paralleltestbed_CORE}
if [ ! -x "$MPI_BIN" ] || ! command -v mpirun >/dev/null 2>&1; then
    echo "SKIP: $MPI_BIN not built, or mpirun not on PATH"; exit 0
fi
SEQ_BIN=${HPCOPT_SEQ_BIN:-}
if [ -z "$SEQ_BIN" ]; then
    module load cmake/3.25.3 >/dev/null 2>&1
    # absolute paths: CMake resolves a relative toolchain file against the build tree first
    if cmake -S "$WT_ROOT" -B "$OM_DIR/seqbuild" -DCMAKE_TOOLCHAIN_FILE="$WT_ROOT/cmake/gnu-seq.cmake" \
            -DCMAKE_BUILD_TYPE=Release -DHPCOPT_BENCH=CORE -DHPCOPT_MPI=OFF -DHPCOPT_OPENMP=ON \
            -DHPCOPT_NIST=ON -DHPCOPT_VALIDATION_TESTS=OFF \
            -DHPCOPT_PYTHON_ROOT=/opt/cesga/2020/software/Core/python/3.9.9 \
            -DHPCOPT_BIN_DIR="$OM_DIR/bin" -DHPCOPT_PROG_SUFFIX=_om > "$OM_DIR/seq_configure.log" 2>&1 \
       && ( cd "$OM_DIR/seqbuild" && make -j8 paralleltestbed ) > "$OM_DIR/seq_build.log" 2>&1; then
        SEQ_BIN=$(ls "$OM_DIR"/bin/paralleltestbed_CORE*_om 2>/dev/null | head -1)
    fi
fi
if [ -z "$SEQ_BIN" ] || [ ! -x "$SEQ_BIN" ]; then
    echo "FAIL: no sequential binary"; tail -5 "$OM_DIR/seq_build.log" 2>/dev/null | sed 's/^/      /'; exit 1
fi
# The recorder of block 1or's fixtures, relinked from this build: it must
# still link against this tree, and the gate subshell below checks that it
# wraps every function of output.c the rest of the build calls.
if [ -f "$OM_DIR/seqbuild/CMakeFiles/paralleltestbed.dir/link.txt" ]; then
    if bash replay/build_recorder.sh "$OM_DIR/seqbuild" "$OM_DIR/bin/rec_seq" > "$OM_DIR/rec.log" 2>&1; then
        echo "ok  : the recorder links against this tree ($(tail -1 "$OM_DIR/rec.log" | grep -o '[0-9]* wrappers'))"
    else
        echo "FAIL: the recorder does not link against this tree"; tail -5 "$OM_DIR/rec.log" | sed 's/^/      /'; FAIL=1
    fi
fi
# Its MPI flavour, for the same coverage check against the objects the MPI
# binary was linked from: the Makefile leaves them next to the sources, so no
# second tree is built, and the check runs whether or not HPCOPT_SEQ_BIN is
# given. -DMPI2 adds the MPI-only wrapper; the include set is build_replayers.sh's.
if [ "$MPI_BIN" = "$WT_ROOT/bin/paralleltestbed_CORE" ]; then
    T=$WT_ROOT
    if mpicc -O0 -DMPI2 -Ireplay -I$T/include -I$T/include/method_module -I$T/include/method_module/eSS \
            -I$T/include/input -I$T/include/structure_data -I$T/include/output -I$T/include/error \
            -I$T/include/method_module_fortran -I$T/benchmarks/bbob -I$T/benchmarks/systemsBiology \
            -I$T/benchmarks/customized -I$T/benchmarks/python -I$T/lib/libxml2/include/libxml2 \
            -I$T/benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/include \
            -c replay/trace_record.c -o "$OM_DIR/trace_record_mpi.o" 2> "$OM_DIR/rec_mpi.log"; then
        echo "ok  : the recorder compiles for the MPI build ($(nm "$OM_DIR/trace_record_mpi.o" | grep -c ' T __wrap_') wrappers)"
    else
        echo "FAIL: the recorder does not compile for the MPI build"; tail -5 "$OM_DIR/rec_mpi.log" | sed 's/^/      /'; FAIL=1
    fi
fi
WT_BEFORE=$(git -C .. status --porcelain --untracked-files=all 2>/dev/null)
# method build detail hdf5 json logfile verbose pair ("-": a fixed <solver> dhc;
# the second ScatterSearch row, at <verbose>0, writes no detail file at all;
# the two roulettes use the pair of the shipped inputs/coshade_bbob_validate.xml)
while read -r M B DT H5 JS LG VB PAIR; do
    d="$OM_DIR/${M}_v$VB"; mkdir -p "$d/cwd"
    ln -s "$WT_ROOT/lib" "$d/cwd/lib"; ln -s "$WT_ROOT/benchmarks" "$d/cwd/benchmarks"
    # dim 10, as these runs have always been. At dim 4 hyper and saCDE used to
    # never finish -- one rank spun in the donor draw of
    # combine_differential_evolution (not draw_donors, which only shade and
    # coshade call), the others waited in a barrier. That is method code, not
    # the output layer this block is about; block 1de holds it.
    bash manifest/make_input.sh "$M" 2 1e12 -1e30 "$VB" "$DT" "$H5" "$JS" "$LG" 10 1 "$PAIR" > "$d/in.xml"
    # < /dev/null: mpirun forwards stdin to rank 0 and would eat this list
    if [ "$B" = mpi ]; then
        ( cd "$d/cwd" && timeout 300 mpirun -np 3 --oversubscribe "$MPI_BIN" "$d/in.xml" "$d/out" ) \
            < /dev/null > "$d/stdout" 2> "$d/stderr"
    else
        ( cd "$d/cwd" && timeout 300 "$SEQ_BIN" "$d/in.xml" "$d/out" ) < /dev/null > "$d/stdout" 2> "$d/stderr"
    fi
    rc=$?
    echo "$M $B $DT $H5 $JS $LG $VB $PAIR" > "$d/args"
    left=$(cd "$d/cwd" && ls -A | tr '\n' ' ')
    if [ "$rc" -ne 0 ]; then
        echo "FAIL: $M ($B) came back rc=$rc"; tail -5 "$d/stdout" | sed 's/^/      /'; FAIL=1
    elif [ "$left" != "benchmarks lib " ]; then
        echo "FAIL: $M wrote into its working directory: $left"; FAIL=1
    else
        echo "ok  : $M ($B, detail=$DT hdf5=$H5 json=$JS logfile=$LG verbose=$VB pair=$PAIR) ran; its cwd is untouched"
    fi
done <<'RUNS'
saCeSS mpi 1 1 1 1 0 -
CeSS mpi 0 1 1 1 0 -
aCeSS_dist mpi 1 0 1 1 0 -
eSSm mpi 1 1 0 0 0 -
hyper mpi 1 0 0 1 0 -
saCDE mpi 0 0 1 1 0 -
coshade mpi 1 1 1 1 0 dhc,nlopt.SBPLX
ScatterSearch seq 1 1 1 1 1 -
ScatterSearch seq 1 1 1 1 0 -
shade seq 1 1 1 1 1 dhc,nlopt.SBPLX
RUNS
if [ "$(git -C .. status --porcelain --untracked-files=all 2>/dev/null)" != "$WT_BEFORE" ]; then
    echo "FAIL: the runs changed the worktree:"
    git -C .. status --porcelain --untracked-files=all | sed 's/^/      /'; FAIL=1
fi
: > "$OM_DIR/ran"
exit $FAIL ) || FAIL=1
( FAIL=0
if [ -f "$OM_DIR/ran" ]; then
    load_gate_env || exit 1
    if [ -f "$OM_DIR/trace_record_mpi.o" ]; then
        python3 replay/test_recorder_coverage.py .. "$OM_DIR/trace_record_mpi.o" || FAIL=1
    else
        echo "      (recorder coverage of the MPI build: HPCOPT_MPI_BIN names another binary than this tree's)"
    fi
    if [ -f "$OM_DIR/seqbuild/trace_record.o" ]; then
        python3 replay/test_recorder_coverage.py "$OM_DIR/seqbuild" || FAIL=1
    else
        echo "      (recorder coverage of the sequential build: HPCOPT_SEQ_BIN was given, so no tree was built)"
    fi
    for d in "$OM_DIR"/*/; do
        [ -f "$d/args" ] || continue
        read -r M B DT H5 JS LG VB PAIR < "$d/args"
        NP=3; [ "$B" = seq ] && NP=1
        LSP=$PAIR; [ "$PAIR" = "-" ] && LSP=""
        python3 check_output_manifest.py "$d/out" --version head --method "$M" --nproc "$NP" \
            --detail "$DT" --hdf5 "$H5" --json "$JS" --logfile "$LG" --verbose "$VB" \
            --maxtime 2 --stdout "$d/stdout" --local-solvers "$LSP" || FAIL=1
    done
fi
exit $FAIL ) || FAIL=1
rm -rf "$OM_DIR"

echo
echo "==================================================================="
echo " 1de. DE DONOR DRAW  (saCDE and hyper with a population the five-donor"
echo "     draw cannot serve: dim 4, and a time guard latched on the 2nd evaluation)"
echo "     [needs the CORE binary and gcc; ~1 minute]"
echo "==================================================================="
# combine_differential_evolution (scattersearchfunctions.f90), the DE kernel of
# saCDE and hyper, draws five donors distinct from the member and from each
# other, so it needs DE_MIN_POPULATION = 6 members. With fewer its rejection
# loops spun forever -- no clock read, no MPI call, no output -- while the other
# ranks waited in the barrier after their loops. Block 1c holds the kernel to
# its contract for 0 to 5 members (every trial vector its parent, no draw);
# this block runs the two ways a real run got there, each with both methods,
# 3 ranks, BBOB f1, <maxtime> 2:
#  * dim 4. hete_param_DE2 floored a DE slave's population at 5, and rank 1
#    (1 x nvar members, best/2) got 5: it hung in its first generation, every
#    run. hyper's rank 1 is a DE slave configured by the same routine. The floor
#    is DE_MIN_POPULATION now, so rank 1 must report 6 members and the run end.
#  * the initial-population clamp. calc_init_solt_and_refset_global cuts
#    dim_refset to the points the initial population really evaluated, with no
#    floor. A stall of a second or more inside a slave's first evaluation makes
#    the run-time guard latch on its second (the reserve is capped at maxtime/2),
#    so the slave is left with 1 member (2 if the stall falls in its second
#    evaluation). That is the diagnosis of block 1om's saCDE run in the gate
#    of 2026-11-19 (rc 124, once in seven runs, not reproduced in 75). Here the
#    stall is made, not waited for: fopen_stall_shim.c, preloaded into the
#    ranks, holds rank 1's first fopen of its anytime_id1.csv -- created at its
#    first new best, i.e. inside its first evaluation -- for 1.5 s. The run must
#    end, and rank 1's anytime record must hold exactly one row: the proof that
#    the guard did latch on its 2nd evaluation, i.e. that the run went where the
#    hang was. No library code is touched to make the stall. On master's binary
#    all four runs below hang.
# A hang is the 120 s timeout of a run that takes about 10 s (>= 4 s of it are
# updateresultsess_'s sleep). Each run starts in its own empty working
# directory with links to lib/ and benchmarks/, as block 1om's do.
DE_DIR=$(mktemp -d)
( FAIL=0; load_binary_env || exit 1
# The third way, which no run here reaches: the slave adaptation's DE size
# (init_adapt_vars floors it at 5) becomes a DE population in adapt_slave. At 3
# ranks the master accepts no DE adaptation (MAX_ADAPT_DE is 0), so the floor
# is held in the source: inside adapt_slave, size_dim_de is raised to
# DE_MIN_POPULATION before the call to adaptation_configuration that takes it.
if awk '
      /^[ \t]*SUBROUTINE adapt_slave[ \t]*[(]/                     { p = 1 }
      p && /size_dim_de[ \t]*[.]LT[.][ \t]*DE_MIN_POPULATION/      { fl = NR }
      p && fl && !cl && /CALL adaptation_configuration/            { cl = NR }
      p && cl && NR <= cl + 2 && /size_dim_de/                     { ok = 1 }
      /^[ \t]*END SUBROUTINE adapt_slave/                          { p = 0 }
      END { exit(ok ? 0 : 1) }
   ' ../src/method_module_fortran/eSS/parallelscattersearchfunctions.f90; then
    echo "ok  : adapt_slave floors the DE adaptation size at DE_MIN_POPULATION before it becomes a population"
else
    echo "FAIL: adapt_slave hands size_dim_de to adaptation_configuration without the DE_MIN_POPULATION floor"; FAIL=1
fi
WT_ROOT=$(cd .. && pwd)
DE_BIN=${HPCOPT_MPI_BIN:-$WT_ROOT/bin/paralleltestbed_CORE}
if [ ! -x "$DE_BIN" ] || ! command -v mpirun >/dev/null 2>&1; then
    echo "SKIP: $DE_BIN not built, or mpirun not on PATH"; exit $FAIL
fi
if ! gcc -shared -fPIC -O0 -o "$DE_DIR/stall.so" fopen_stall_shim.c -ldl 2> "$DE_DIR/stall.log"; then
    echo "FAIL: fopen_stall_shim.c did not build"; tail -5 "$DE_DIR/stall.log" | sed 's/^/      /'; exit 1
fi
# method dim stall_ms
while read -r M DIM STALL; do
    d="$DE_DIR/${M}_d${DIM}_s$STALL"; mkdir -p "$d/cwd"
    ln -s "$WT_ROOT/lib" "$d/cwd/lib"; ln -s "$WT_ROOT/benchmarks" "$d/cwd/benchmarks"
    # verbose 0, detail 1, hdf5 0, json 0, logfile 1. detail 1 because the
    # anytime CSV is written only when the run writes files, and is KEPT only
    # with detail 1: with detail 0 and a merged format the run folds it into
    # results.json/h5 and deletes it (output_drop_detail_files)
    bash manifest/make_input.sh "$M" 2 1e12 -1e30 0 1 0 0 1 "$DIM" 1 - > "$d/in.xml"
    if [ "$STALL" -gt 0 ]; then
        PRE="-x LD_PRELOAD=$DE_DIR/stall.so -x HPCOPT_STALL_PATH=/anytime_id1.csv -x HPCOPT_STALL_MS=$STALL"
    else
        PRE=""
    fi
    # < /dev/null: mpirun forwards stdin to rank 0 and would eat this list
    # shellcheck disable=SC2086
    ( cd "$d/cwd" && timeout 120 mpirun -np 3 --oversubscribe $PRE "$DE_BIN" "$d/in.xml" "$d/out" ) \
        < /dev/null > "$d/stdout" 2> "$d/stderr"
    rc=$?
    what="$M at dim $DIM"; [ "$STALL" -gt 0 ] && what="$what, rank 1 stalled ${STALL} ms in its first evaluation"
    if [ "$rc" -eq 124 ]; then
        echo "FAIL: $what hung (timeout 120 s): a DE slave spinning in the donor draw"
        tail -3 "$d/stdout" | sed 's/^/      /'; FAIL=1; continue
    elif [ "$rc" -ne 0 ]; then
        echo "FAIL: $what came back rc=$rc"; tail -5 "$d/stdout" | sed 's/^/      /'
        tail -5 "$d/stderr" | sed 's/^/      /'; FAIL=1; continue
    fi
    if [ "$STALL" -eq 0 ]; then
        n1=$(grep -a -E -o 'ID SLAVE: +1 +Refset size: +[0-9]+' "$d/stdout" | grep -o '[0-9]*$' | head -1)
        if [ "${n1:-0}" -ge 6 ]; then
            echo "ok  : $what ended (rc 0); rank 1 started with $n1 members, not 5"
        else
            echo "FAIL: $what ended, but rank 1 reports '${n1:-no}' members (expected >= 6)"; FAIL=1
        fi
    else
        f=$(find "$d/out" -name anytime_id1.csv 2>/dev/null | head -1)
        rows=-1; [ -n "$f" ] && rows=$(( $(wc -l < "$f") - 1 ))
        if [ "$rows" -eq 1 ]; then
            echo "ok  : $what ended (rc 0); its anytime record holds 1 row: the guard latched on its 2nd evaluation"
        else
            echo "FAIL: $what ended, but rank 1's anytime record holds '$rows' rows, not 1: the stall did not leave it"
            echo "      the 1-member population this case is about (${f:-no anytime_id1.csv under $d/out})"; FAIL=1
        fi
    fi
done <<'RUNS'
saCDE 4 0
hyper 4 0
saCDE 10 1500
hyper 10 1500
RUNS
exit $FAIL ) || FAIL=1
rm -rf "$DE_DIR"

echo
echo "==================================================================="
echo " 1or. OUTPUT REPLAY  (recorded output calls replayed through this tree's"
echo "     output.c and the May-2026 one; every difference has a rule)"
echo "     [needs mpicc, not the CORE binary; ~2 minutes]"
echo "==================================================================="
# The one comparison of two output layers that the algorithm cannot spoil:
# seven real runs were recorded call by call (validation/replay/traces, made by
# record_fixtures.sh, each proven faithful before it was kept), and here the
# same calls are fed to src/output/output.c and to the May-2026 output.c
# vendored in replay/baseline_b2. After the closed list of rules in
# replay/allowlist_b2.py -- each one a documented delta with its commit -- the
# two must write the same bytes, and the head replay must still hash to what it
# did when the fixtures were made: a change of output.c that alters what it
# writes from the same calls fails here until it has its delta, its rule and
# new digests. Each replay's exit code is kept next to it and judged by
# compare_replays.py: 0 from head, and from b2 either 0 or what EXIT_OK names
# (b2's plot() ended master-method runs with exit(1)). The replays run from the
# temporary directory with relative roots: the May-2026 layer keeps paths in
# 100-byte buffers.
VD=$(pwd)
RP_DIR=$(mktemp -d)
( FAIL=0; load_gate_env || exit 1
if gcc -O0 -Ireplay -o "$RP_DIR/tc" test_trace_codec.c -lm; then "$RP_DIR/tc" "$RP_DIR" || FAIL=1
else echo "FAIL: test_trace_codec.c did not build"; FAIL=1; fi
python3 replay/test_compare_replays.py || FAIL=1
python3 replay/test_check_fidelity.py || FAIL=1
exit $FAIL ) || FAIL=1
( FAIL=0; load_binary_env || exit 1
if ! command -v mpicc >/dev/null 2>&1 || ! command -v mpirun >/dev/null 2>&1; then
    echo "SKIP: mpicc or mpirun is not on PATH"; exit 0
fi
if ! bash replay/build_replayers.sh "$RP_DIR/bin" all > "$RP_DIR/build.log" 2>&1; then
    echo "FAIL: the replay harnesses did not build"; tail -20 "$RP_DIR/build.log" | sed 's/^/      /'; exit 1
fi
for fx in replay/traces/*/; do
    n=$(basename "$fx"); mkdir -p "$RP_DIR/tr/$n"
    for g in "$fx"trace.rank*.gz; do gzip -dc "$g" > "$RP_DIR/tr/$n/$(basename "$g" .gz)"; done
    np=$(ls "$RP_DIR/tr/$n" | grep -c '^trace\.rank')
    for v in head b2; do
        mkdir -p "$RP_DIR/$v/$n"
        if [ -f "${fx}mpi" ]; then
            ( cd "$RP_DIR" && mpirun -np "$np" --oversubscribe "./bin/replay_${v}_mpi" "tr/$n/trace" "$v/$n/out" ) \
                < /dev/null > /dev/null 2>&1
        else
            ( cd "$RP_DIR" && "./bin/replay_${v}_seq" "tr/$n/trace" "$v/$n/out" ) < /dev/null > /dev/null 2>&1
        fi
        echo $? > "$RP_DIR/$v/$n/rc"
    done
done
: > "$RP_DIR/ran"
exit $FAIL ) || FAIL=1
( FAIL=0
if [ -f "$RP_DIR/ran" ]; then
    load_gate_env || exit 1
    ( cd "$RP_DIR" && python3 "$VD/replay/compare_replays.py" b2 head ) || FAIL=1
    ( cd "$RP_DIR" && python3 "$VD/replay/check_digests.py" head "$VD/replay/traces" ) || FAIL=1
    # no fixture ends without an evaluable point: that path (D20) on a synthetic trace
    python3 "$VD/replay/test_replay_abort.py" "$RP_DIR/bin/replay_head_seq" || FAIL=1
fi
exit $FAIL ) || FAIL=1
rm -rf "$RP_DIR"

echo
echo "==================================================================="
echo " 1z. PER-SOLVE RNG LIFETIME  (initrng* release what they replace)"
echo "==================================================================="
# initrngrandomserial_ and initrngrandomparallel_ run once per SOLVE, not once
# per process: every method calls one of them at entry (scattersearch.f90:83,
# shade.f90:99, sacess.f90:80, coshade.f90:89, acessdist.f90:106, cess.f90:109,
# essm.f90:105, sacde.f90:82, hyper.f90:80) and execute_Solver is re-entered for
# every run of a suite, while exptotal is created exactly once (main_file.c:166).
# Before the fix each solve after the first leaked one gsl_rng (5 000 B) plus the
# seed array -- 300 kB over the 60 solves of the noiseBBOB suite on a single
# rank, measured by the MPI sanitizer campaign of task 6.7. The sequential
# campaign of 6.6 could not see it: every route there ran one solve per process.
# The two functions are compiled VERBATIM out of the shipped source, the way
# finalize_algorithm and initbestvars already are, so what is tested is the code
# that ships and not a copy of it.
( FAIL=0
RNGD=$(mktemp -d)
awk '
    $0 ~ /^void initrngrandomserial_[(]/   { p = 1 }
    $0 ~ /^void initrngrandomparallel_[(]/ { p = 1 }
    p { print }
    p && $0 ~ /^}$/                        { p = 0 }
' ../src/method_module/common_solver_operations.c > "$RNGD"/initrng.inc
if [ "$(grep -c '^}$' "$RNGD"/initrng.inc)" -ne 2 ]; then
    echo "FAIL: initrngrandomserial_/initrngrandomparallel_ not found in common_solver_operations.c"
    FAIL=1
elif gcc -O1 -o "$RNGD"/test_rng_reinit test_rng_reinit.c -I"$RNGD" 2>/dev/null; then
    "$RNGD"/test_rng_reinit || FAIL=1
else
    echo "FAIL: test_rng_reinit.c did not build"; FAIL=1
fi
rm -rf "$RNGD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 1td. COOPERATIVE TEARDOWN UNDER RENDEZVOUS  (destroyasynch* and a worker's"
echo "     own send return when a migration finds its receiver's one slot full)"
echo "     [needs mpicc, not the CORE binary; ~20 s]"
echo "==================================================================="
# Every asynchronous channel of parallel_functions_cooperative_eSS.c is ONE
# posted Irecv per peer and tag, re-posted only from the search loop. Two sends
# in a row with no test in between leave the second one unmatched; above the
# transport's eager limit (8 KiB with OpenMPI 4.1.1 + UCX 1.11.2 here) it is a
# rendezvous that only the receiver can complete, and the destructors waited
# for it with MPI_Wait and then entered MPI_Barrier: a permanent hang at the end
# of a solve (real runs with UCX_RNDV_THRESH=0, and at the default settings
# with B1-sized messages and 12 ranks on one core: the 2026-11-13 validation).
# test_coop_teardown.c builds that state on purpose against the SHIPPED source
# -- tag 150 both ways for destroyasynchinitmasterandwindows_ (saCeSS, saCDE,
# hyper, coshade), tag 100 round the ring for destroyasynchvars_ (aCeSS_dist)
# -- and inside the loop, where sendbestsolutionslave_ waits for its own
# unmatched send: after a stop, the master's (phase C) or the worker's own
# st_sent (phase E), a third point must make it give up (it waited forever: the
# same deadlock one step earlier, seen with the destructors already fixed);
# with no stop known (phase D) it must still wait and then send, which the
# master proves by receiving every worker's third point. It checks that every
# rank's second send is still pending, and passes when every call returns on
# every rank (a 30-s alarm reports the deadlock as FAIL). Two payloads: 16384
# doubles (128 KiB, a rendezvous between ranks of one node) and 1763 (the
# COSHADE message of B1, 14 104 B). A pair the transport serves eagerly
# exercises nothing: the test says SKIP and names it. At 16384 doubles between
# the three ranks of this node only an eager-limit override in the environment
# (UCX_RNDV_THRESH and the like) does that, so a SKIP there fails the block; at
# 1763 it stays a SKIP.
TD_INC="-I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/systemsBiology -I../benchmarks/customized -I../benchmarks/python -I../benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/include"
( FAIL=0; load_binary_env || exit 1
if ! command -v mpicc >/dev/null 2>&1 || ! command -v mpirun >/dev/null 2>&1; then
    echo "SKIP: mpicc or mpirun is not on PATH"; exit 0
fi
TDD=$(mktemp -d)
if mpicc -O0 -no-pie -std=gnu11 -DGNU -DMPI2 -fcommon -o "$TDD/ttd" test_coop_teardown.c \
       ../src/method_module/eSS/parallel_functions_cooperative_eSS.c $TD_INC -lm > "$TDD/build.log" 2>&1; then
    for pl in 16384 1763; do
        # < /dev/null: mpirun forwards stdin to rank 0
        timeout 120 mpirun -np 3 --oversubscribe "$TDD/ttd" "$pl" < /dev/null > "$TDD/run_$pl.out" 2>&1
        rc=$?
        grep '^ok  :\|^SKIP:\|^FAIL:' "$TDD/run_$pl.out"
        if [ "$rc" -ne 0 ] || grep -q '^FAIL:' "$TDD/run_$pl.out"; then
            echo "FAIL: test_coop_teardown with $pl doubles per message: rc=$rc"; FAIL=1
        elif [ "$pl" = 16384 ] && grep -q '^SKIP:' "$TDD/run_$pl.out"; then
            tdenv=$(env | grep -E '^(UCX_|OMPI_MCA_)' | grep -v '^OMPI_MCA_orte_tmpdir_base=' | sort | tr '\n' ' ')
            echo "FAIL: 128 KiB between three ranks of one node went eagerly, so this block tested nothing:"
            echo "      the environment raises the eager limit (UCX_*/OMPI_MCA_* set: ${tdenv:-none})"
            FAIL=1
        fi
    done
else
    echo "FAIL: test_coop_teardown.c did not build"; tail -5 "$TDD/build.log" | sed 's/^/      /'; FAIL=1
fi
rm -rf "$TDD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 2. HARNESS GATE  (synthetic providers end-to-end + report)"
echo "==================================================================="
( FAIL=0; load_gate_env || exit 1
python3 run_validation.py --out results/selfcheck || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 3. AMIGO INTEGRITY  (cost/R/J/gradient at an in-bounds point, 9 benchmarks)"
echo "     [needs the CORE binary + module env]"
echo "==================================================================="
# The library under test is the one THIS checkout's sources build
# (tools/build_amigo_so.sh), pointed at with HPCOPT_AMIGO_SO -- not the shared
# copy every checkout's in-tree symlink resolves to, which only changes when
# somebody rebuilds it for everyone. A caller's own HPCOPT_AMIGO_SO wins (to
# measure the deployed copy, say). A binary that ignores HPCOPT_AMIGO_SO (one
# built before it existed) measures the shared copy and says so in its log.
#
# --expected-fail is empty: B1 and B3, the standing KNOWN FAIL of this block
# until 2026-10-22 (calcjamigo_ came back with an identically zero Jacobian on
# both), pass since the sensitivity fixes of fix/amigo-sensitivities
# (internal note 2026-10-22-amigo-sensitivities). A name listed there that
# passes says so in its PASS line; one that fails prints KNOWN FAIL and does not
# set the exit code.
( FAIL=0; load_binary_env || exit 1
if ! have_component "libAMIGO kernel"; then
    skip_component "libAMIGO kernel" || FAIL=1
elif [ -f ../bin/paralleltestbed_CORE ]; then
    _amigo_tmp=""
    if [ -z "${HPCOPT_AMIGO_SO:-}" ]; then
        _amigo_tmp=$(mktemp -d "${TMPDIR:-/tmp}/amigo_so.XXXXXX")
        ( cd .. && bash tools/build_amigo_so.sh "$_amigo_tmp" ) || { echo "FAIL: build of libAMIGObench.so"; exit 1; }
        export HPCOPT_AMIGO_SO=$_amigo_tmp/libAMIGObench.so
    fi
    echo "libAMIGObench.so under test: $HPCOPT_AMIGO_SO"
    ( cd .. && python3 validation/test_amigo_integrity.py --expected-fail "" ) || FAIL=1
    [ -n "$_amigo_tmp" ] && rm -rf "$_amigo_tmp"
else
    echo "SKIP: ../bin/paralleltestbed_CORE not built"
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 3s. AMIGO SENSITIVITIES  (J against finite differences of R, B5 B3 B1,"
echo "     and the objective at fixed points to the last bit)"
echo "==================================================================="
# validation/test_amigo_sensitivities.py: builds libAMIGObench.so from this
# checkout and validation/amigo_jac_probe.c, and checks the Jacobian of the
# three BioPreDyn problems on which every derivative-based local solver failed
# (B5 non-finite, B3 and B1 identically zero) against central differences of
# the residuals at a tighter reference tolerance, on the columns the differences
# resolve. It also locks the costs of every AMIGO benchmark at fixed points to
# the bits the deployed library gave (the objective of the running campaigns)
# and checks that AMIGO_MAXERRFAILS reaches the integrator. ~5 min, no CORE
# binary: gcc and numpy.
( FAIL=0; load_gate_env || exit 1
if ! have_component "libAMIGO kernel"; then
    skip_component "libAMIGO kernel" || FAIL=1
elif ! have_component "AMIGO result fixtures"; then
    skip_component "AMIGO result fixtures" || FAIL=1
else
    ( cd .. && python3 validation/test_amigo_sensitivities.py ) || FAIL=1
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 3t. AMIGO TIME GUARD  (an evaluation in progress at <maxtime> is stopped:"
echo "     the library's guard, and a 4-s B4 run)  [HPCOPT_SEQ_BIN; ~3 min]"
echo "==================================================================="
# validation/test_amigo_time_guard.py. One AMIGO evaluation is a CVODES solve per
# experiment, and on B4 one can run for minutes -- the step size collapses to
# 1e-322 in a state solve, to 1e-12 in a sensitivity solve -- with nothing able to
# end it (internal note 2026-10-22-amigo-time-bound). libAMIGObench.so asks the
# CORE binary's "is the run's time up?" (amigo_set_time_guard, answered by
# ls_budget_deadline_passed) as a solve starts and every 64 right-hand-side calls,
# and ends the solve as a failed one on a yes. lib: the library built from this
# checkout (or the caller's HPCOPT_AMIGO_SO) exports the guard; a guard that never
# says yes leaves cost, residuals and Jacobian bit for bit; one that says yes stops
# a solve at once, and one in progress within a fraction of a second. run/check: a
# 4-s ScatterSearch run of B4 whose second <point> collapses ends within 6 s of its
# <maxtime> with a valid anytime record (it took ~55 s). The sequential half is
# $HPCOPT_SEQ_BIN.
if ! have_component "libAMIGO kernel"; then
    skip_component "libAMIGO kernel" || FAIL=1
elif ! have_component "AMIGO result fixtures"; then
    skip_component "AMIGO result fixtures" || FAIL=1
else
TG_DIR=$(mktemp -d "${TMPDIR:-/tmp}/amigo_tg.XXXXXX")
( FAIL=0; load_gate_env || exit 1
if [ -n "${HPCOPT_AMIGO_SO:-}" ]; then
    echo "$HPCOPT_AMIGO_SO" > "$TG_DIR/so"
else
    ( cd .. && bash tools/build_amigo_so.sh "$TG_DIR/so_build" ) || { echo "FAIL: build of libAMIGObench.so"; exit 1; }
    echo "$TG_DIR/so_build/libAMIGObench.so" > "$TG_DIR/so"
fi
( cd .. && python3 validation/test_amigo_time_guard.py lib --so "$(cat "$TG_DIR/so")" ) || FAIL=1
exit $FAIL ) || FAIL=1
( FAIL=0; load_binary_env || exit 1
LSB=""
B=${HPCOPT_BIN:-../bin/paralleltestbed_CORE}
[ -x "$B" ] && LSB="$B"
if [ -n "${HPCOPT_SEQ_BIN:-}" ] && [ -x "$HPCOPT_SEQ_BIN" ] && [ "$HPCOPT_SEQ_BIN" != "$B" ]; then
    LSB="$LSB $HPCOPT_SEQ_BIN"
fi
mkdir -p "$TG_DIR/e2e"
if [ -z "$LSB" ] || [ ! -s "$TG_DIR/so" ]; then
    echo "SKIP: no CORE binary or no library to run (build bin/paralleltestbed_CORE, or give HPCOPT_SEQ_BIN)"
    echo "no CORE binary or library" > "$TG_DIR/e2e/SKIP"
else
    HPCOPT_AMIGO_SO=$(cat "$TG_DIR/so") python3 test_amigo_time_guard.py run "$TG_DIR/e2e" $LSB || FAIL=1
fi
exit $FAIL ) || FAIL=1
( FAIL=0; load_gate_env || exit 1
python3 test_amigo_time_guard.py check "$TG_DIR/e2e" || FAIL=1
exit $FAIL ) || FAIL=1
rm -rf "$TG_DIR"
fi

echo
echo "==================================================================="
echo " 3p. PEtab SIGMA RESIDUALS  (PEtab_PL_v4_0_0: the cost is 0.5 ||R||^2"
echo "     plus a constant with this checkout's glue; an unfinished simulation"
echo "     has no residuals; the Jacobian pass finishes at the nominal point;"
echo "     v3.0.1 untouched)  [~10 min]"
echo "==================================================================="
# PEtab_PL_v4_0_0 estimates 17 noise parameters, so its cost carries
# 0.5 sum(log(2 pi sigma^2)), a term of x that AMICI's plain residuals do not:
# nl2sol and fides.gn minimised another function (negative-cost audit
# 2026-10-23, item 13). Its glue asks AMICI for the sigma residuals
# (Model::setAddSigmaResiduals), and then cost - 0.5 ||R||^2 is a constant. The
# deployed lib_cell_cycle_petab_bench.so is one shared build, so the library
# under test is built from this checkout (tools/build_petab_so.sh, reading the
# shared build's other objects) into TMPDIR, and measured at the variants' points
# (validation/petab_sigma_residuals.py: the nominal point, 1 % and 5 % of the box
# around it, the noise parameters scaled, two in-box points): on v4.0.0 the
# offset must be the same at every point the simulation reaches, and on v3.0.1,
# whose glue is not this one, every cost and residual bit for bit the deployed
# library's. And a simulation AMICI does not finish has NO residuals and NO
# Jacobian (PL_4_0_0_UNFINISHED_SIMULATION in the glue): runAmiciSimulation
# returns with rdata->status set and `res` still 0 at the measured points it did
# not reach, which the glue used to pass on as residuals. At the corner points
# (points --corners, the nominal point last) every residual pass is complete,
# and the Jacobian pass at the first one -- every coordinate at its upper bound,
# where the forward-sensitivity solve does not finish (CVODES' corrector fails
# to converge at t = 18585) -- must hand back nothing (unfinished --min-empty 1);
# the deployed library's verdict is printed for the record. And the Jacobian
# pass must FINISH where it should: with the sensitivities in CVODES' local
# error test (AMICI's default) it did not finish at the nominal point, nor at
# 277 of the 280 campaign best points, so nl2sol.dn2gb never got a Jacobian;
# the glue keeps them out of the error test (PL_4_0_0_JACOBIAN_SOLVER). At the
# nominal point and at the first jittered point (1 % of the box, seed 1) the
# pass must hand back a finite Jacobian, and at the second, where the adjoint
# gradient exists, J^T R must match it (petab_sigma_residuals.py jacobian:
# median relative error over the components <= 1e-4; measured 2.1e-7). The
# points need h5py (the gate python), the library and the evaluations the
# binary's runtime.
if ! have_component "PLANG problems"; then
    skip_component "PLANG problems" || FAIL=1
else
SR_DIR=$(mktemp -d "${TMPDIR:-/tmp}/petab_sr.XXXXXX")
( FAIL=0; load_gate_env || exit 1
for b in 1 4; do
    ( cd .. && python3 validation/petab_sigma_residuals.py points --bench $b --out "$SR_DIR/points_b$b.txt" ) || FAIL=1
done
( cd .. && python3 validation/petab_sigma_residuals.py points --bench 4 --corners --out "$SR_DIR/corners_b4.txt" ) || FAIL=1
exit $FAIL ) || FAIL=1
( FAIL=0; load_binary_env || exit 1
SR_DEP=$(cd .. && pwd)/benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin/lib_cell_cycle_petab_bench.so
if ! ( cd .. && bash tools/build_petab_so.sh "$SR_DIR/so" ); then
    echo "FAIL: tools/build_petab_so.sh"; tail -5 "$SR_DIR/so/build.log" | sed 's/^/      /'; exit 1
fi
SR_SO=$SR_DIR/so/lib_cell_cycle_petab_bench.so
cd ..
for t in so dep; do
    s=$SR_SO; [ $t = dep ] && s=$SR_DEP
    for b in 1 4; do
        TMPDIR=$SR_DIR python3 validation/petab_sigma_residuals.py dump --so "$s" --bench $b \
            --points "$SR_DIR/points_b$b.txt" --out "$SR_DIR/${t}_b$b.npz" > "$SR_DIR/${t}_b$b.log" 2>&1 \
            || { echo "FAIL: dump $t bench $b"; tail -3 "$SR_DIR/${t}_b$b.log" | sed 's/^/      /'; FAIL=1; }
    done
    TMPDIR=$SR_DIR python3 validation/petab_sigma_residuals.py dump --so "$s" --bench 4 --jac --deriv-points 1 \
        --points "$SR_DIR/corners_b4.txt" --out "$SR_DIR/${t}_c4.npz" > "$SR_DIR/${t}_c4.log" 2>&1 \
        || { echo "FAIL: dump $t corners bench 4"; tail -3 "$SR_DIR/${t}_c4.log" | sed 's/^/      /'; FAIL=1; }
done
if python3 validation/petab_sigma_residuals.py unfinished "$SR_DIR/so_c4.npz" --min-empty 1 > "$SR_DIR/unf_so.txt" 2>&1; then
    echo "ok  : v4.0.0, this checkout's glue, $(grep -c '' "$SR_DIR/corners_b4.txt" | awk '{print $1 - 2}') corner points and the nominal: $(grep '^unfinished:' "$SR_DIR/unf_so.txt" | cut -c13-) -- an unfinished simulation hands back nothing"
else
    echo "FAIL: v4.0.0, this checkout's glue: an unfinished simulation is passed on as residuals"
    sed 's/^/      /' "$SR_DIR/unf_so.txt"; FAIL=1
fi
python3 validation/petab_sigma_residuals.py unfinished "$SR_DIR/dep_c4.npz" --min-empty 1 > "$SR_DIR/unf_dep.txt" 2>&1
echo "      (the deployed library at the corners, for the record: $(grep '^unfinished:' "$SR_DIR/unf_dep.txt" | cut -c13-))"
if python3 validation/petab_sigma_residuals.py offset "$SR_DIR/so_b4.npz" > "$SR_DIR/off_so.txt" 2>&1; then
    echo "ok  : v4.0.0, this checkout's glue: $(grep '^offset:' "$SR_DIR/off_so.txt")"
else
    echo "FAIL: v4.0.0, this checkout's glue: cost - 0.5 ||R||^2 is not a constant"
    sed 's/^/      /' "$SR_DIR/off_so.txt"; FAIL=1
fi
python3 validation/petab_sigma_residuals.py offset "$SR_DIR/dep_b4.npz" > "$SR_DIR/off_dep.txt" 2>&1
echo "      (the deployed library on v4.0.0, for the record: $(grep '^offset:' "$SR_DIR/off_dep.txt"))"
if python3 validation/petab_sigma_residuals.py compare "$SR_DIR/so_b1.npz" "$SR_DIR/dep_b1.npz" > "$SR_DIR/cmp.txt" 2>&1; then
    echo "ok  : v3.0.1: cost and residuals bit for bit the deployed library's ($(tail -1 "$SR_DIR/cmp.txt" | cut -c7-60))"
else
    echo "FAIL: v3.0.1 moved:"; sed 's/^/      /' "$SR_DIR/cmp.txt" | head -10; FAIL=1
fi
TMPDIR=$SR_DIR python3 validation/petab_sigma_residuals.py dump --so "$SR_SO" --bench 4 --grad --jac --deriv-points 2 \
    --points "$SR_DIR/points_b4.txt" --out "$SR_DIR/so_j4.npz" > "$SR_DIR/so_j4.log" 2>&1 \
    || { echo "FAIL: dump so bench 4 with the Jacobian pass"; tail -3 "$SR_DIR/so_j4.log" | sed 's/^/      /'; FAIL=1; }
if python3 validation/petab_sigma_residuals.py jacobian "$SR_DIR/so_j4.npz" > "$SR_DIR/jac_so.txt" 2>&1; then
    echo "ok  : v4.0.0, this checkout's glue: the Jacobian pass finishes at the nominal point and at nominal+1 % (seed 1): $(grep '^point  1:' "$SR_DIR/jac_so.txt" | sed 's/.*J^T R vs/J^T R vs/; s/ (tol.*//')"
else
    echo "FAIL: v4.0.0, this checkout's glue: the Jacobian pass"
    sed 's/^/      /' "$SR_DIR/jac_so.txt"; FAIL=1
fi
exit $FAIL ) || FAIL=1
rm -rf "$SR_DIR"
fi

echo
echo "==================================================================="
echo " 4. NIST StRD PORT  (the vendored C++ port, and the C seam over it)"
echo "==================================================================="
# The 27 NIST StRD problems arrived as a vendored C++17 port (task 7.1) with
# its own ten-test suite, which is what "make nist-tests" runs. Two of those
# ten are the reason the block is here rather than left to whoever remembers
# to run it:
#
#   * test_certified reproduces the certified SSR of all 27 problems to 1e-9
#     relative (1e-18 ABSOLUTE for lanczos1-3, whose certified SSR is so small
#     that the relative check would be vacuous). It is the only thing standing
#     between a compiler flag change and a silently wrong benchmark family:
#     the port is validated against MATLAB and -ffp-contract=off is what keeps
#     it that way, so an object rebuilt without that flag has to fail HERE.
#   * test_capi is the only test in the repo compiled as C. It links the same
#     objects the CORE binary links and checks the extern "C" seam the C
#     benchmark calls: bad ids come back as -1/NaN instead of an exception
#     crossing into a C frame, and the Jacobian really is column-major
#     J[i + j*m] -- checked against central differences, and checked that the
#     row-major reading does NOT match, so the check cannot pass by accident.
#
# Cost: about a minute, most of it test_golden (982540 comparisons).
#
# Its own environment, like every block above. Not the gate one: the port is
# built with $(CXX) = mpicxx, which python/3.10.8 and gcc alone do not provide.
# Not load_binary_env either: this block compiles, it does not run the CORE
# binary, and it has no business failing because libpython3.9 moved.
( FAIL=0
module load cesga/2020 gcc openmpi/4.0.5_ft3 >/dev/null 2>&1
for _tool in gcc mpicxx; do
    if ! command -v "$_tool" >/dev/null 2>&1; then
        echo "FAIL: $_tool is not on PATH after"
        echo "      'module load cesga/2020 gcc openmpi/4.0.5_ft3'. The NIST"
        echo "      objects are built with mpicxx and test_capi with gcc, so"
        echo "      there is no verdict this block could give without both."
        exit 1
    fi
done
( cd .. && make nist-tests ) || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 5. NIST FRAMEWORK BENCHMARK  (typebench nist through output_function)"
echo "==================================================================="
# Block 4 checks the PORT. This one checks what the library actually calls:
# benchmarks/nist/nist_bench.c. It links the REAL nist_bench.c and the REAL
# src/method_module/ls_gn.c against the same four NIST objects the CORE binary
# links, and stubs exactly one thing -- hpcopt_setup_sampling_space -- so that a unit
# test does not have to drag the whole solver layer in with it.
#
# What would be silently wrong without this block, and is therefore what it
# asserts:
#
#   * The request-flag matrix. compute_residual / compute_jacobian /
#     compute_gradient decide what comes back, and both the sizes and the
#     pointers are checked for every combination: a benchmark that fills R
#     when only the cost was asked for pays for a model evaluation per point
#     that nobody reads, and one that leaves size_r at 0 while setting R hands
#     nl2sol a buffer it will never look at.
#   * g == 2*J^T*R, and ls_gn_convention("nist") == GN_SSQ with
#     ls_gn_alpha(GN_SSQ) == 2, in the SAME test. The 2 in the gradient and
#     the 2 in the Gauss-Newton Hessian are the same 2; a gradient scaled
#     differently from the Hessian is a Newton step of the wrong length, and
#     nothing in a run would say so.
#   * value == sum(R^2) BIT-EXACT, and J against the port's complex-step
#     golden to 1e-12 entry by entry, in the column-major layout J[i + j*m]
#     that calcj_ and fides.gn read.
#   * The port's 1e300 sentinel becomes value = DBL_MAX with every size 0 and
#     every pointer NULL. The test first asserts that the point it uses really
#     does trip the sentinel and is NOT a NaN -- NaN from the seam means the
#     CALL failed, which is a different failure, and testing isnan() for a
#     non-evaluable point would classify every one of them as evaluable.
#   * The certified point of all 27 problems, reached through
#     nist_suite_next_function, which is also what proves the suite rebuilds
#     every per-dimension array when the dimension changes from 2 (misra1a) to
#     9 (enso).
#
# Same environment as block 4, for the same reason: gcc compiles the test and
# mpicxx built the objects it links, and neither load_gate_env (no mpicxx) nor
# load_binary_env (fails on a missing libpython, which this block does not
# need) provides both.
( FAIL=0
module load cesga/2020 gcc openmpi/4.0.5_ft3 >/dev/null 2>&1
for _tool in gcc mpicxx; do
    if ! command -v "$_tool" >/dev/null 2>&1; then
        echo "FAIL: $_tool is not on PATH after"
        echo "      'module load cesga/2020 gcc openmpi/4.0.5_ft3'. The NIST"
        echo "      objects are built with mpicxx and this test with gcc, so"
        echo "      there is no verdict this block could give without both."
        exit 1
    fi
done
NB=$(mktemp -d)
NBOBJ="../benchmarks/nist/src/nist.o ../benchmarks/nist/src/nist_models.o ../benchmarks/nist/src/nist_jacobian.o ../benchmarks/nist/src/nist_capi.o"
# Built through the Makefile and not by a hand-copied command line: the port's
# -ffp-contract=off lives in one place and a second copy of it here could
# drift away from it without anything failing.
# CAPTURED, NOT DISCARDED. Both commands below used to end in 2>/dev/null, so
# the one thing a build failure has to say -- which file, which line, which
# symbol -- went nowhere, and the block reported "did not build" about a
# compiler error nobody could see. The log is printed only when the command
# fails, so a green run is as quiet as it was.
if ! ( cd .. && make benchmarks/nist/src/nist.o benchmarks/nist/src/nist_models.o \
                     benchmarks/nist/src/nist_jacobian.o benchmarks/nist/src/nist_capi.o \
     ) > "$NB"/objects.log 2>&1; then
    echo "FAIL: the NIST objects did not build"
    sed 's/^/      /' "$NB"/objects.log
    FAIL=1
fi
# Absolute, because the test binary runs from $NB and not from validation/.
NBJAC=$( cd .. && pwd )/benchmarks/nist/test/golden/nist_golden_jac.csv
if gcc -std=gnu11 -O2 -Wall -Wextra -ffp-contract=off -o "$NB"/test_nist_bench \
        test_nist_bench.c ../benchmarks/nist/nist_bench.c \
        ../src/method_module/ls_gn.c -DNIST_JAC_PATH="\"$NBJAC\"" \
        -I../include -I../include/method_module -I../include/method_module/eSS -I../include/input -I../include/structure_data -I../include/output -I../include/error -I../include/method_module_fortran -I../benchmarks/bbob -I../benchmarks/nist -I../benchmarks/nist/include \
        $NBOBJ -lstdc++ -lm > "$NB"/build.log 2>&1; then
    "$NB"/test_nist_bench || FAIL=1
else
    echo "FAIL: test_nist_bench.c did not build"
    sed 's/^/      /' "$NB"/build.log
    FAIL=1
fi
rm -rf "$NB"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 5b. NIST DERIVATIVE HARNESS  (gradient and Jacobian vs finite"
echo "     differences, through the CORE binary)"
echo "==================================================================="
# Blocks 4 and 5 check the port and the callback IN C, against a golden file
# and against each other. This one closes the loop the other way round: it takes
# the numbers the binary hands a solver and differentiates the cost it hands the
# same solver, numerically, with no analytic knowledge of the model anywhere in
# the harness. A Jacobian that is right against the golden file and wrong
# against the function the library evaluates would pass blocks 4 and 5 and fail
# here, and that is the whole reason to spend the seconds.
#
# What it asserts, per problem, over a battery of points in the certified box:
#
#   * g against central differences of the cost, over a step sweep, and J
#     against central differences of the residuals -- max_rel < 1e-6 on the
#     WORST component, not the median.
#   * The two LSQ identities of this family IN ITS OWN CONVENTION: f == r.r and
#     g == 2*J^T*r, from the same evaluation. NIST minimises the sum of squares
#     and not half of it, which is what ls_gn.c records as GN_SSQ; a harness
#     that assumed the halved convention would report a factor of two here.
#   * The cost is the same double whether the caller asked for derivatives or
#     not -- the two routes through the C seam.
#   * The certified SSR at the certified point, with the tolerance the VTR uses.
#
# THE GATE ENVIRONMENT, and the binary run inside it. numpy and h5py live in
# python/3.10.8 while the CORE binary is linked against python/3.9.9; the
# provider gives the SUBPROCESS the 3.9 library path and leaves the interpreter
# running the harness alone (validation/derivcheck/providers/nist.py), so the
# two module environments do not have to be loaded at once -- which they cannot
# be.
( FAIL=0; load_gate_env || exit 1
if [ ! -x ../bin/paralleltestbed_CORE ]; then
    echo "SKIP: ../bin/paralleltestbed_CORE not built"
    exit 0
fi
NDD=$(mktemp -d)
# Four problems spanning the family: bennett5 (n=3, m=154, the hardest of the
# 27), gauss1 (n=8, m=250, eight parameters and the largest m), misra1a (n=2,
# m=14, the smallest) and thurber (n=7, m=37, a rational model). Adding ids
# costs about a second each.
python3 run_validation.py --provider nist --ids 1,7,18,26 \
        --dump-dir "$NDD" --out results/nist || FAIL=1
rm -rf "$NDD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 5c. NIST HARNESS NEGATIVE CONTROL  (four derivative defects injected"
echo "     on purpose; every one must come out red)  [needs the CORE binary]"
echo "==================================================================="
# Block 5b is the green half of one statement and this is the other half.
#
# The NIST provider could only be built by relaxing the shared verifier in four
# places (derivcheck/finite_diff.py and derivcheck/verify.py: a
# provider-supplied finite-difference scale, a provider-supplied derivative
# floor, one step per component, and the exclusion of an entry the differences
# do not resolve). Each of those makes the check EASIER somewhere -- they had
# to, because the old rules reported a 1.6e-01 "error" against a Jacobian that
# is analytically exact, on a box whose parameters span four orders of
# magnitude. A gate that has been made easier and is never re-proved has
# stopped being a gate, so the proof runs beside it, every time.
#
# Four defects, one per property 5b claims to check, times the same four ids
# 5b runs = 16 verdicts, and all 16 must be RED. A GREEN line here is the
# failure: it says the harness would have accepted that defect in the library.
# The first of the four, ScaledGrad, is the convention defect this whole family
# exists to prevent -- the gradient of sum(r^2) reported as if the cost were
# half of it, which is what ls_gn.c records as GN_SSQ to stop.
#
# Same environment as 5b, and the same reason: the harness runs on
# python/3.10.8 while the provider hands the binary subprocess the 3.9 library
# path.
( FAIL=0; load_gate_env || exit 1
# $HPCOPT_BIN, when set, names the binary to dump from; the default is the one
# the Makefile builds. Same hook as blocks 1p/1r/1s/1u/3/6. The path is
# resolved from validation/, which is where the provider calls abspath on it.
NCBIN="${HPCOPT_BIN:-../bin/paralleltestbed_CORE}"
if [ ! -x "$NCBIN" ]; then
    echo "SKIP: $NCBIN not built"
    exit 0
fi
NCD=$(mktemp -d)
HPCOPT_BIN="$NCBIN" NIST_DUMP_DIR="$NCD"     python3 test_nist_derivcheck_negative.py || FAIL=1
rm -rf "$NCD"
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 6. NIST SHIPPED INPUTS  (27 problems + the sweep, XML and JSON twins)"
echo "     [needs the CORE binary + module env]"
echo "==================================================================="
# inputs/nist/ and inputs/nist_suite.* are GENERATED, all 56 of them, by
# tools/gen_nist_inputs.py over bin/nist_info. Three things have to hold, and
# this block fails on each of them separately so the line says which:
#
#   * THE DIRECTORY IS WHAT THE GENERATOR WRITES. `--check` rebuilds all 56
#     files in memory and compares them with the files on disk, without writing
#     anything into the tree. A file edited by hand instead of through the
#     generator shows up here as DIFFERS with its name -- the rule
#     tools/gen_campaign_json.py already states for inputs/campaign_json, which is
#     that there must be no way to mistake a stale file for an intended edit.
#     It also re-runs bin/nist_info, so a change in the port that moves a box
#     makes the shipped inputs wrong HERE rather than three hours into a run.
#
#   * EVERY ONE OF THE 56 LOADS. --dump-config over each file: 27 problems and
#     the sweep, in both formats. The XML validator counts lb/ub against dim
#     before any setup runs, so a generated placeholder box of the wrong length
#     is ERROR[37] and never reaches typebench nist at all.
#
#   * THE TWINS SAY THE SAME THING. The two dumps must be byte-identical, pair
#     by pair. Block 1u makes that claim for every shipped XML against a JSON
#     the generator produces ON THE SPOT; it therefore says nothing about the
#     .json files that are actually checked in next to them. This block dumps
#     the SHIPPED JSON. The two are different statements and the shipped file
#     is the one a user runs.
#
# load_binary_env and not the gate one: this block runs the CORE binary, and
# the same environment supplies the gcc and the mpicxx `make nist-info` needs.
( FAIL=0; load_binary_env || exit 1
cd .. || exit 1
# $HPCOPT_BIN, when set, names the binary to exercise; the default is the
# one the Makefile builds, so a plain run of this script is unchanged. Same
# hook as blocks 1p/1r/1s/1u/3, added so that ctest can point this block at
# the CMake binary.
NIBIN="${HPCOPT_BIN:-./bin/paralleltestbed_CORE}"
if [ ! -x "$NIBIN" ]; then
    echo "SKIP: $NIBIN not built"
    exit 0
fi
# bin/nist_info is the oracle tools/gen_nist_inputs.py reads -- its line 77 is
# a hard-coded os.path.join(ROOT, "bin", "nist_info") and it takes neither an
# argument nor an environment variable -- and it is a build product either
# build system can write: `make nist-info` here, the nist_info target in
# CMakeLists.txt there. Build it ONLY when it is missing or older than the
# port sources, so that a caller who has already built it (ctest has) does
# not have to drive the Makefile in a tree somebody else may be building in.
# The freshness test is stricter than the Makefile rule it replaces: that one
# compares bin/nist_info against the three .o files, this one against the
# sources those .o are made of.
if [ -x bin/nist_info ] && \
   [ -z "$(find benchmarks/nist/tools/nist_info.c benchmarks/nist/src \
                benchmarks/nist/include -newer bin/nist_info -print -quit \
                2>/dev/null)" ]; then
    echo "nist-info: bin/nist_info is newer than the port sources, not rebuilt"
elif ! make nist-info >/dev/null 2>&1; then
    echo "FAIL: 'make nist-info' did not build bin/nist_info, which is where the"
    echo "      generator reads dim/lb/ub from. Without it --check below cannot"
    echo "      run at all, and the verdict would be about nothing."
    exit 1
fi
python3 tools/gen_nist_inputs.py --check || FAIL=1
NID=$(mktemp -d)
# A SEQUENTIAL binary refuses saCeSS -- the method of every NIST input -- with
# ERROR[32] before it prints a configuration. On one, each pair is compared under
# ScatterSearch instead: the same one-line edit to both files, everything else
# exactly what is shipped (a ctest run of a gnu-seq build points HPCOPT_BIN here).
"$NIBIN" --dump-config inputs/bbob_validate.xml > /dev/null 2>&1
niprobe=$?
NISEQ=0; [ "$niprobe" -eq 32 ] && NISEQ=1
nipairs=0; nieq=0; nibad=0
for nix in inputs/nist/*.xml inputs/nist_suite.xml; do
    nij="${nix%.xml}.json"
    if [ "$NISEQ" -eq 1 ]; then
        sed 's/<method name="saCeSS">/<method name="ScatterSearch">/' "$nix" > "$NID"/seq.xml
        sed 's/"@name": "saCeSS"/"@name": "ScatterSearch"/' "$nij" > "$NID"/seq.json
        nix_in="$NID"/seq.xml; nij_in="$NID"/seq.json
    else
        nix_in="$nix"; nij_in="$nij"
    fi
    "$NIBIN" --dump-config "$nix_in" > "$NID"/x.out 2>"$NID"/x.err; nircx=$?
    "$NIBIN" --dump-config "$nij_in" > "$NID"/j.out 2>"$NID"/j.err; nircj=$?
    nipairs=$((nipairs+1))
    if [ "$nircx" -ne 0 ] || [ "$nircj" -ne 0 ]; then
        echo "FAIL: $nix dumped rc=$nircx and its JSON twin rc=$nircj"
        head -4 "$NID"/x.err "$NID"/j.err | sed 's/^/      /'
        nibad=$((nibad+1))
        continue
    fi
    if cmp -s "$NID"/x.out "$NID"/j.out; then
        nieq=$((nieq+1))
    else
        echo "FAIL: $nix and its shipped JSON twin do not parse to the same"
        echo "      configuration:"
        diff "$NID"/x.out "$NID"/j.out | head -10 | sed 's/^/      /'
        nibad=$((nibad+1))
    fi
done
rm -rf "$NID"
echo "nist inputs: $nipairs XML/JSON pairs dumped, $nieq identical, $nibad bad"
# 27 certified problems plus the sweep. Hard-coded so that a generator that
# silently stops writing files fails here instead of reporting 0 of 0 green.
if [ "$nipairs" -ne 28 ]; then
    echo "FAIL: expected 28 pairs (27 NIST problems + the sweep), found $nipairs"
    FAIL=1
fi
[ "$nibad" -eq 0 ] || FAIL=1
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 6f. NIST LOCAL SEARCH FROM THE OFFICIAL START POINTS"
echo "     (--localsolve-nist)  [needs the CORE binary + module env]"
echo "==================================================================="
# The NIST problems are the reference test of a local solver: certified optima
# and two official start points each, start1 far from the solution and start2
# near it. No input runs a local solver from a given point -- the methods start
# theirs from their own population -- so --localsolve-nist (src/localsolve_nist.c)
# runs ONE search of a C wrapper from one start point, in natural coordinates or
# in the log variant's (which an input reaches too: NIST accepts <log_scale> 1
# since 2026-10-23), and prints the certified SSR it reaches. Here, misra1a
# from both start points: nl2sol.dn2gb and fides.gn in natural coordinates and
# fides and fides.gn in the log variant -- which takes fides' E map and both chain
# rules end to end on a residual problem -- each to the certified SSR
# (|f - fcert| <= 1e-6 fcert + 1e-18). The mode runs every local solver of the
# input's list: the other eight through call_local_solver, with the set-up
# ScatterSearch makes before its first local search (localsolve_one.f90) --
# dhc, the five NLopt ones and cmaes on misra1a from start 2, misqp, which stops
# on its own test at <tol>'s accuracy, on boxbod from both -- each to the
# certified SSR; a name off the input's list is a usage error. The full sweeps
# (27 problems x 2 starts) are measurements, not suite checks:
# internal note 2026-10-22-fides, internal note 2026-10-22-local-solvers-integration.
#
# The binaries. The sequential build: $HPCOPT_SEQ_BIN, else
# bin/paralleltestbed_CORE_gnu-seq (the Makefile's TOOLCHAIN=gnu-seq), else
# bin/paralleltestbed_CORE_gnu-seq_cmake (CMake's name for it) -- block 1um's
# order. The binary of the block: $HPCOPT_BIN, else bin/paralleltestbed_CORE
# (the default `make BENCH=CORE`, the MPI build), else that sequential build,
# so a tree with only a sequential build (`make clean; make BENCH=CORE
# TOOLCHAIN=gnu-seq`) runs every check below in it. dhc and misqp run only in
# the sequential build (below): under the default `make BENCH=CORE` alone, with
# no sequential build in bin/ and no HPCOPT_SEQ_BIN, those checks SKIP and say
# so. Nothing ties a sequential binary found in bin/ to the tree under test --
# `make clean` spares the _cmake one (the Makefile's clean excludes *_cmake), and
# CMake writes into the source bin/ by default -- so the block names the one it
# uses, path and md5.
( FAIL=0; load_binary_env || exit 1
cd .. || exit 1
LNSEQ="${HPCOPT_SEQ_BIN:-}"
if [ -z "$LNSEQ" ]; then
    for _c in ./bin/paralleltestbed_CORE_gnu-seq ./bin/paralleltestbed_CORE_gnu-seq_cmake; do
        if [ -x "$_c" ]; then LNSEQ=$_c; break; fi
    done
fi
LNBIN="${HPCOPT_BIN:-./bin/paralleltestbed_CORE}"
[ -x "$LNBIN" ] || LNBIN="$LNSEQ"
if [ -z "$LNBIN" ] || [ ! -x "$LNBIN" ]; then
    echo "SKIP: no CORE binary to run (build bin/paralleltestbed_CORE or TOOLCHAIN=gnu-seq, or give HPCOPT_BIN / HPCOPT_SEQ_BIN)"
    exit 0
fi
LN_MPI=0
ldd "$LNBIN" 2>/dev/null | grep -q libmpi && LN_MPI=1
# ln_bin PATH: the path, absolute (and what a link points to), and the md5
ln_bin() {
    local p
    p="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
    [ -L "$p" ] && p="$p -> $(readlink -f "$p")"
    echo "$p (md5 $(md5sum < "$1" | cut -c1-32))"
}
if [ "$LN_MPI" = 0 ]; then
    echo "sequential binary for dhc and misqp (the block's binary): $(ln_bin "$LNBIN")"
elif [ -n "$LNSEQ" ] && [ -x "$LNSEQ" ]; then
    echo "sequential binary for dhc and misqp: $(ln_bin "$LNSEQ")"
else
    echo "sequential binary for dhc and misqp: none (${LNSEQ:+HPCOPT_SEQ_BIN=$LNSEQ is not executable; }the binary is the MPI build)"
fi
for spec in "nl2sol.dn2gb 1 0" "nl2sol.dn2gb 2 0" "fides.gn 1 0" "fides.gn 2 0" \
            "fides 1 1" "fides 2 1" "fides.gn 1 1" "fides.gn 2 1"; do
    set -- $spec
    out=$(timeout 120 "$LNBIN" --localsolve-nist "$1" 18 "$2" "$3" 2>&1); lrc=$?
    line=$(printf '%s\n' "$out" | grep -a '^LSNIST' | tail -1)
    if [ "$lrc" -eq 0 ] && printf '%s\n' "$line" | grep -q ' reached=1 '; then
        echo "ok  : misra1a, $1 from start$2, $([ "$3" = 1 ] && echo log variant || echo natural): the certified SSR ($(printf '%s\n' "$line" | grep -o 'f=[^ ]*') $(printf '%s\n' "$line" | grep -o 'evals=[0-9]*'))"
    else
        echo "FAIL: misra1a, $1 from start$2, log_search $3: rc $lrc, ${line:-no LSNIST line}"
        printf '%s\n' "$out" | grep -av '^\[20' | tail -5 | sed 's/^/      /'; FAIL=1
    fi
done
# dhc and misqp, the two Fortran ones, test for cooperative migration messages in
# the MPI build, which a search started before MPI_Init cannot: the MPI build refuses
# them cleanly and the sequential build (LNSEQ, found and named above) runs them.
if [ "$LN_MPI" = 1 ]; then
    for s in dhc misqp; do
        out=$(timeout 60 "$LNBIN" --localsolve-nist $s 18 2 2>&1); lrc=$?
        if [ "$lrc" -eq 2 ] && printf '%s\n' "$out" | grep -q "sequential build only"; then
            echo "ok  : the MPI build refuses $s cleanly (rc 2): its search needs a cooperative method's MPI state"
        else
            echo "FAIL: the MPI build gave rc $lrc on $s, not the refusal"; FAIL=1
        fi
    done
fi
for spec in "dhc 18 2" "nlopt.SBPLX 18 2" "nlopt.BOBYQA 18 2" "nlopt.PRAXIS 18 2" "nlopt.LBFGS 18 2" \
            "nlopt.VAR1 18 2" "cmaes 18 2" "misqp 27 1" "misqp 27 2"; do
    set -- $spec
    LSBIN="$LNBIN"
    if [ "$LN_MPI" = 1 ] && { [ "$1" = dhc ] || [ "$1" = misqp ]; }; then
        LSBIN="$LNSEQ"
        if [ -z "$LSBIN" ] || [ ! -x "$LSBIN" ]; then
            echo "SKIP: $1 runs only in the sequential build (give HPCOPT_SEQ_BIN, or build TOOLCHAIN=gnu-seq)"; continue
        fi
    fi
    out=$(timeout 120 "$LSBIN" --localsolve-nist "$1" "$2" "$3" 0 10000 60 2>&1); lrc=$?
    line=$(printf '%s\n' "$out" | grep -a '^LSNIST' | tail -1)
    if [ "$lrc" -eq 0 ] && printf '%s\n' "$line" | grep -q ' reached=1 '; then
        echo "ok  : NIST $(printf '%s\n' "$line" | grep -o 'name=[^ ]*'), $1 from start$3, natural: the certified SSR ($(printf '%s\n' "$line" | grep -o 'f=[^ ]*') $(printf '%s\n' "$line" | grep -o 'evals=[0-9]*'))"
    else
        echo "FAIL: NIST id $2, $1 from start$3: rc $lrc, ${line:-no LSNIST line}"
        printf '%s\n' "$out" | grep -av '^\[20' | tail -5 | sed 's/^/      /'; FAIL=1
    fi
done
timeout 60 "$LNBIN" --localsolve-nist ipopt 18 1 > /dev/null 2>&1; lrc=$?
if [ "$lrc" -eq 2 ]; then
    echo "ok  : a name off the input's list of local solvers is a usage error (rc 2)"
else
    echo "FAIL: --localsolve-nist ipopt gave rc $lrc, expected the usage error 2"; FAIL=1
fi
# A start point of the caller's (x:<v1>,...,<vn>, natural coordinates): misra1a's
# start2 written out is start 2 itself -- the same search, value for value -- and
# a point with the wrong number of values, or outside the box, is a usage error.
o2=$(timeout 60 "$LNBIN" --localsolve-nist nl2sol.dn2gb 18 2 2>&1 | grep -a '^LSNIST' | tail -1)
ox=$(timeout 60 "$LNBIN" --localsolve-nist nl2sol.dn2gb 18 x:250,0.0005 2>&1 | grep -a '^LSNIST' | tail -1)
k2=$(printf '%s\n' "$o2" | grep -o -e ' f=[^ ]*' -e ' evals=[^ ]*' -e ' f0=[^ ]*' | tr -d '\n')
kx=$(printf '%s\n' "$ox" | grep -o -e ' f=[^ ]*' -e ' evals=[^ ]*' -e ' f0=[^ ]*' | tr -d '\n')
if [ -n "$k2" ] && [ "$k2" = "$kx" ] && printf '%s\n' "$ox" | grep -q ' start=x '; then
    echo "ok  : misra1a from x:250,0.0005 is the search from start 2 ($k2)"
else
    echo "FAIL: misra1a from x:250,0.0005 is not the search from start 2:"
    echo "      start 2: ${o2:-no LSNIST line}"; echo "      x:     : ${ox:-no LSNIST line}"; FAIL=1
fi
for bad in x:250 x:250,0.0005,1 x:250,abc x:1e9,0.0005; do
    timeout 60 "$LNBIN" --localsolve-nist nl2sol.dn2gb 18 "$bad" > /dev/null 2>&1; lrc=$?
    if [ "$lrc" -eq 2 ]; then
        echo "ok  : start $bad is a usage error (rc 2)"
    else
        echo "FAIL: --localsolve-nist nl2sol.dn2gb 18 $bad gave rc $lrc, expected the usage error 2"; FAIL=1
    fi
done
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 6g. LOCAL SEARCHES THAT MUST NOT LOSE GROUND  (--localsolve-nist from"
echo "     the points where a wrapper's defect shows)  [needs the CORE binary]"
echo "==================================================================="
# The NIST verification of 2026-10-23 found the local-search wrappers wasting or
# losing ground at points no official start point reaches. Each case below is
# one such point, found by sweeping random starts through --localsolve-nist
# (start x:, natural coordinates), and the line says what the search must do
# there. internal note 2026-11-13-to-master has the measurements.
#   A. gauss1 with its third Gaussian centred far outside the data (b7 = 1622,
#      b8 = 51.6): the Jacobian's columns of b6, b7, b8 hold subnormals and
#      zeros, NL2SOL's Levenberg-Marquardt step is NaN in every coordinate
#      (DL7SVN), and that point went to the objective -- with HPCOPT_CHECK_BOX=1
#      ERROR[60], without it ~130 wasted evaluations. It must be neither
#      evaluated nor counted: the search ends at once at the best point it
#      evaluated, here the start.
# The binary of the block and the sequential build are found as in block 6f
# (a tree with only a sequential build runs every check in it; under the default
# `make BENCH=CORE` alone the dhc checks SKIP), and the sequential binary that
# runs dhc is named, path and md5, as there.
( FAIL=0; load_binary_env || exit 1
cd .. || exit 1
LNSEQ="${HPCOPT_SEQ_BIN:-}"
if [ -z "$LNSEQ" ]; then
    for _c in ./bin/paralleltestbed_CORE_gnu-seq ./bin/paralleltestbed_CORE_gnu-seq_cmake; do
        if [ -x "$_c" ]; then LNSEQ=$_c; break; fi
    done
fi
LNBIN="${HPCOPT_BIN:-./bin/paralleltestbed_CORE}"
[ -x "$LNBIN" ] || LNBIN="$LNSEQ"
if [ -z "$LNBIN" ] || [ ! -x "$LNBIN" ]; then
    echo "SKIP: no CORE binary to run (build bin/paralleltestbed_CORE or TOOLCHAIN=gnu-seq, or give HPCOPT_BIN / HPCOPT_SEQ_BIN)"
    exit 0
fi
LN_MPI=0
ldd "$LNBIN" 2>/dev/null | grep -q libmpi && LN_MPI=1
# ln_bin PATH: the path, absolute (and what a link points to), and the md5
ln_bin() {
    local p
    p="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
    [ -L "$p" ] && p="$p -> $(readlink -f "$p")"
    echo "$p (md5 $(md5sum < "$1" | cut -c1-32))"
}
if [ "$LN_MPI" = 0 ]; then
    echo "sequential binary for dhc (the block's binary): $(ln_bin "$LNBIN")"
elif [ -n "$LNSEQ" ] && [ -x "$LNSEQ" ]; then
    echo "sequential binary for dhc: $(ln_bin "$LNSEQ")"
else
    echo "sequential binary for dhc: none (${LNSEQ:+HPCOPT_SEQ_BIN=$LNSEQ is not executable; }the binary is the MPI build)"
fi
# lsn_field LINE KEY: the value of KEY= on an LSNIST line
lsn_field() { printf '%s\n' "$1" | tr ' ' '\n' | sed -n "s/^$2=//p" | head -1; }
# A.
XG1=x:91.264158309420679,0.0058523175435251555,89.868377290076282,66.489841873384222,20.017296555253083,33.665659695907614,1621.7828898662654,51.553255890727989
out=$(HPCOPT_CHECK_BOX=1 timeout 120 "$LNBIN" --localsolve-nist nl2sol.dn2gb 7 "$XG1" 0 80 2>&1); lrc=$?
line=$(printf '%s\n' "$out" | grep -a '^LSNIST' | tail -1)
ev=$(lsn_field "$line" evals); f=$(lsn_field "$line" f); f0=$(lsn_field "$line" f0)
if [ "$lrc" -eq 0 ] && [ -n "$ev" ] && [ "$ev" -le 3 ] && [ "$f" = "$f0" ] && \
   printf '%s\n' "$out" | grep -q "trial point that is not finite"; then
    echo "ok  : A. gauss1 where NL2SOL's step is NaN: the point is not evaluated (HPCOPT_CHECK_BOX=1 quiet), the search ends at once ($ev evaluations) at its start (f=$f)"
else
    echo "FAIL: A. gauss1 where NL2SOL's step is NaN: rc $lrc (60 = the NaN point reached the objective), ${line:-no LSNIST line}"
    printf '%s\n' "$out" | grep -a -e 'ERROR' -e 'WARNING' | head -3 | sed 's/^/      /'; FAIL=1
fi
#   B. A search never hands back a point worse than its start: it returns the
#      best point it evaluated, and the start is the first. nl2sol.dn2gb on
#      eckerle4's plateau (the Gaussian misses the data) ends in singular
#      convergence, IV(1) = 7, with X a step it never evaluated -- f 0.69970 ->
#      1.64618 -- and in the log variant from gauss1's point above, X a few ulps
#      worse than the start. Both must hand back the start itself (xsame=1).
XE4=x:7.0778209180054956,13.090316577828933,326.62298221163235
for spec in "5 $XE4 0 30 eckerle4-plateau" "7 $XG1 1 80 gauss1-log-variant"; do
    set -- $spec
    line=$(timeout 120 "$LNBIN" --localsolve-nist nl2sol.dn2gb "$1" "$2" "$3" "$4" 2>/dev/null | grep -a '^LSNIST' | tail -1)
    f=$(lsn_field "$line" f); f0=$(lsn_field "$line" f0); xs=$(lsn_field "$line" xsame)
    if [ -n "$f" ] && [ "$xs" = 1 ] && [ "$f" = "$f0" ]; then
        echo "ok  : B. nl2sol.dn2gb on $5: no point better than the start, and the start is handed back (f=$f, xsame=1)"
    else
        echo "FAIL: B. nl2sol.dn2gb on $5 handed back f=${f:-?} from a start of f0=${f0:-?} (xsame=${xs:-?}): ${line:-no LSNIST line}"
        FAIL=1
    fi
done
# dhc and its unit box: a search that finds nothing better hands back its start
# through (x0 - XL)/(XU - XL) * (XU - XL) + XL, a few ulps away -- misra1d from
# its certified point's neighbourhood, at K = 1 and 10 (2 and 20 evaluations).
# dhc runs in the sequential build only (block 6f): LNSEQ, found and named at
# the top of this block, when the block's binary is the MPI build.
LSBIN="$LNBIN"
if [ "$LN_MPI" = 1 ]; then LSBIN="$LNSEQ"; fi
if [ -z "$LSBIN" ] || [ ! -x "$LSBIN" ]; then
    echo "SKIP: dhc runs only in the sequential build (give HPCOPT_SEQ_BIN, or build TOOLCHAIN=gnu-seq)"
else
    XM1D=x:437.36970753999998,0.00030227324449000001
    for ev in 2 20; do
        line=$(timeout 120 "$LSBIN" --localsolve-nist dhc 21 "$XM1D" 0 $ev 2>/dev/null | grep -a '^LSNIST' | tail -1)
        f=$(lsn_field "$line" f); f0=$(lsn_field "$line" f0); xs=$(lsn_field "$line" xsame)
        if [ -n "$f" ] && [ "$xs" = 1 ] && [ "$f" = "$f0" ]; then
            echo "ok  : B. dhc on misra1d with $ev evaluations: no point better than the start, and the start is handed back bit for bit (xsame=1)"
        else
            echo "FAIL: B. dhc on misra1d with $ev evaluations handed back f=${f:-?} from f0=${f0:-?}, xsame=${xs:-?} (1 = the start itself): ${line:-no LSNIST line}"
            FAIL=1
        fi
    done
    #   C. dhc makes at most <evalmax> evaluations, the start's included. When
    #      the evaluation that reached the budget was also an improvement, dhc
    #      evaluated once more (budget + 1: 143 of 300 random starts on mgh10 at
    #      K = 1, 32 of 300 at K = 10); with <evalmax> 1 it evaluated a neighbour
    #      of the start the budget had already spent.
    XMG1=x:0.17030447786390387,334812.52137847216,18433.518015940484
    XMG2=x:1.9901945089704831,380370.45532968867,13638.76068641683
    for spec in "$XMG1 1" "$XMG1 3" "$XMG2 30"; do
        set -- $spec
        line=$(timeout 120 "$LSBIN" --localsolve-nist dhc 16 "$1" 0 "$2" 2>/dev/null | grep -a '^LSNIST' | tail -1)
        ev=$(lsn_field "$line" evals)
        if [ -n "$ev" ] && [ "$ev" -le "$2" ]; then
            echo "ok  : C. dhc on mgh10 with <evalmax> $2: $ev evaluations"
        else
            echo "FAIL: C. dhc on mgh10 with <evalmax> $2 made ${ev:-?} evaluations: ${line:-no LSNIST line}"
            FAIL=1
        fi
    done
    #   F. dhc from a start whose cost is above 1d30 (review of 2026-11-13): its
    #      "no trial yet" marker was 1d30, so from mgh10's (1, 4000, 35) -- cost
    #      7.5e40 -- or (1, 400000, 35) -- the port's DBL_MAX -- the inner loop
    #      never ran and dhc adopted its never-written trial vector, whatever the
    #      heap held. At <evalmax> 1 the start must come back itself after one
    #      evaluation; at 50 the search must not depend on the heap (the same
    #      result under two malloc fill bytes) and not end above its start.
    XF1=x:1,4000,35
    XF2=x:1,400000,35
    for spec in "$XF1 1" "$XF2 1"; do
        set -- $spec
        line=$(timeout 120 "$LSBIN" --localsolve-nist dhc 16 "$1" 0 "$2" 2>/dev/null | grep -a '^LSNIST' | tail -1)
        ev=$(lsn_field "$line" evals); f=$(lsn_field "$line" f); f0=$(lsn_field "$line" f0); xs=$(lsn_field "$line" xsame)
        if [ -n "$ev" ] && [ "$ev" -le 1 ] && [ "$xs" = 1 ] && [ "$f" = "$f0" ]; then
            echo "ok  : F. dhc on mgh10 from $1 (f0=$f0) with <evalmax> 1: the start itself after $ev evaluation"
        else
            echo "FAIL: F. dhc on mgh10 from $1 with <evalmax> 1: evals=${ev:-?} xsame=${xs:-?} f=${f:-?} f0=${f0:-?} (the start itself after 1 evaluation expected)"
            FAIL=1
        fi
    done
    l1=$(GLIBC_TUNABLES=glibc.malloc.tcache_count=0 MALLOC_PERTURB_=192 timeout 120 "$LSBIN" \
         --localsolve-nist dhc 16 "$XF1" 0 50 2>/dev/null | grep -a '^LSNIST' | tail -1)
    l2=$(GLIBC_TUNABLES=glibc.malloc.tcache_count=0 MALLOC_PERTURB_=193 timeout 120 "$LSBIN" \
         --localsolve-nist dhc 16 "$XF1" 0 50 2>/dev/null | grep -a '^LSNIST' | tail -1)
    k1="$(lsn_field "$l1" f) $(lsn_field "$l1" evals) $(lsn_field "$l1" xsame)"
    k2="$(lsn_field "$l2" f) $(lsn_field "$l2" evals) $(lsn_field "$l2" xsame)"
    if [ -n "$l1" ] && [ "$k1" = "$k2" ] && \
       awk -v f="$(lsn_field "$l1" f)" -v f0="$(lsn_field "$l1" f0)" 'BEGIN { exit !(f + 0 <= f0 + 0) }'; then
        echo "ok  : F. dhc on mgh10 from $XF1 with <evalmax> 50: the same search under two malloc fill bytes (f, evals, xsame = $k1), not above its start"
    else
        echo "FAIL: F. dhc on mgh10 from $XF1 with <evalmax> 50 depends on the heap or ends above its start:"
        echo "      fill 192: ${l1:-no LSNIST line}"; echo "      fill 193: ${l2:-no LSNIST line}"; FAIL=1
    fi
fi
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 6h. fidesc ON THE 27 NIST PROBLEMS  (--localsolve-nist, both official"
echo "     start points, both spaces, both builds)  [needs the CORE binary]"
echo "==================================================================="
# The BFGS half: fidesc_nist_sweep.sh runs fidesc from both official start
# points of all 27 NIST problems, in natural coordinates and in the log variant,
# with the settings fides-cpp's own NIST sweep was measured with (<evalmax> 5000,
# 60 s per search). Every search must end cleanly with a code the adapter documents
# (not -100), and at least the measured number must reach the certified SSR:
# fidesc runs fides 0.8.2's default options, so its absolute ftol/gtol are not
# fides-cpp's relative ones and its counts are its own (measured 2026-12-07: natural 41/54, log 39/54 on
# both builds; fides-cpp: 48/54 in each space). The binaries are found as in block 6f: the block's binary
# ($HPCOPT_BIN, else bin/paralleltestbed_CORE, else the sequential build) and,
# when it is another file, the sequential build ($HPCOPT_SEQ_BIN, else
# bin/paralleltestbed_CORE_gnu-seq, else bin/paralleltestbed_CORE_gnu-seq_cmake):
# the sweep runs on both, so both toolchains are measured. A tree with one build
# runs it once and says so.
( FAIL=0; load_binary_env || exit 1
export OPENBLAS_NUM_THREADS=1
cd .. || exit 1
FH_MIN_NAT=41
FH_MIN_LOG=39
LNSEQ="${HPCOPT_SEQ_BIN:-}"
if [ -z "$LNSEQ" ]; then
    for _c in ./bin/paralleltestbed_CORE_gnu-seq ./bin/paralleltestbed_CORE_gnu-seq_cmake; do
        if [ -x "$_c" ]; then LNSEQ=$_c; break; fi
    done
fi
LNBIN="${HPCOPT_BIN:-./bin/paralleltestbed_CORE}"
[ -x "$LNBIN" ] || LNBIN="$LNSEQ"
if [ -z "$LNBIN" ] || [ ! -x "$LNBIN" ]; then
    echo "SKIP: no CORE binary to run (build bin/paralleltestbed_CORE or TOOLCHAIN=gnu-seq, or give HPCOPT_BIN / HPCOPT_SEQ_BIN)"
    exit 0
fi
FH_BINS="$LNBIN"
if [ -n "$LNSEQ" ] && [ -x "$LNSEQ" ] && [ "$(readlink -f "$LNSEQ")" != "$(readlink -f "$LNBIN")" ]; then
    FH_BINS="$FH_BINS $LNSEQ"
else
    echo "note: one build only; give HPCOPT_SEQ_BIN (or build TOOLCHAIN=gnu-seq) to measure the other toolchain too"
fi
for _b in $FH_BINS; do
    echo "binary: $(cd "$(dirname "$_b")" && pwd)/$(basename "$_b") (md5 $(md5sum < "$_b" | cut -c1-32))"
    bash validation/fidesc_nist_sweep.sh fidesc "$_b" "$FH_MIN_NAT" "$FH_MIN_LOG" || FAIL=1
done
exit $FAIL ) || FAIL=1

echo
echo "==================================================================="
echo " 6i. fidesc.gn ON THE 27 NIST PROBLEMS  (--localsolve-nist, both official"
echo "     start points, both spaces, both builds)  [needs the CORE binary]"
echo "==================================================================="
# Block 6h for fidesc.gn: fidesc with the exact Hessian of the class's
# Gauss-Newton convention (NIST: 2 J^T J), FIDES_FUN_FGH and no update scheme.
# Same sweep, same binaries, same rules; fides-cpp's fides.gn reaches 53/54 in
# each space, and its one miss (mgh17 from start 1) defeats nl2sol too.
( FAIL=0; load_binary_env || exit 1
export OPENBLAS_NUM_THREADS=1
cd .. || exit 1
FI_MIN_NAT=42
FI_MIN_LOG=43
LNSEQ="${HPCOPT_SEQ_BIN:-}"
if [ -z "$LNSEQ" ]; then
    for _c in ./bin/paralleltestbed_CORE_gnu-seq ./bin/paralleltestbed_CORE_gnu-seq_cmake; do
        if [ -x "$_c" ]; then LNSEQ=$_c; break; fi
    done
fi
LNBIN="${HPCOPT_BIN:-./bin/paralleltestbed_CORE}"
[ -x "$LNBIN" ] || LNBIN="$LNSEQ"
if [ -z "$LNBIN" ] || [ ! -x "$LNBIN" ]; then
    echo "SKIP: no CORE binary to run (build bin/paralleltestbed_CORE or TOOLCHAIN=gnu-seq, or give HPCOPT_BIN / HPCOPT_SEQ_BIN)"
    exit 0
fi
FI_BINS="$LNBIN"
if [ -n "$LNSEQ" ] && [ -x "$LNSEQ" ] && [ "$(readlink -f "$LNSEQ")" != "$(readlink -f "$LNBIN")" ]; then
    FI_BINS="$FI_BINS $LNSEQ"
else
    echo "note: one build only; give HPCOPT_SEQ_BIN (or build TOOLCHAIN=gnu-seq) to measure the other toolchain too"
fi
for _b in $FI_BINS; do
    echo "binary: $(cd "$(dirname "$_b")" && pwd)/$(basename "$_b") (md5 $(md5sum < "$_b" | cut -c1-32))"
    bash validation/fidesc_nist_sweep.sh fidesc.gn "$_b" "$FI_MIN_NAT" "$FI_MIN_LOG" || FAIL=1
done
exit $FAIL ) || FAIL=1

# (Opens with a banner like a block's, so that --only cuts the last block before it.)
echo
echo "==================================================================="
echo " SKIPPED FOR A COMPONENT NOT IN THIS TREE: $(grep -c '^block ' "$HPCOPT_SUITE_SKIPS") whole blocks, $(grep -c '^part ' "$HPCOPT_SUITE_SKIPS") parts of blocks"
echo "==================================================================="
sort "$HPCOPT_SUITE_SKIPS" | uniq -c | sed 's/^/    /'
[ "$_SKIPS_OWN" = 1 ] && rm -f "$HPCOPT_SUITE_SKIPS"

echo
if [ "$FAIL" -eq 0 ]; then
    echo ">>> LOGIN-NODE SUITE: ALL GREEN"
else
    echo ">>> LOGIN-NODE SUITE: FAILURES (see above)"
fi
exit $FAIL
