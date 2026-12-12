#!/bin/bash
#
# Regression test for the MPI request discipline of the cooperative C layer
# (src/method_module/eSS/parallel_functions_cooperative_eSS.c).
#
# Design rule under test (D-C): every MPI_Isend / MPI_Irecv request is either
# waited on before its buffer is reused or freed, or released with
# MPI_Request_free right after posting when the buffer is persistent. A run
# that obeys it reaches MPI_Finalize with no outstanding request.
#
# The Open MPI 4.0.5 module on this machine is built without internal debug
# support, so its own "--mca mpi_show_handle_leaks 1" prints nothing (it is
# still passed below, so the test keeps working on a debug build). The count is
# produced instead by validation/mpi_request_probe.c, an LD_PRELOAD shim that
# wraps every request-creating and request-completing MPI call and prints one
# "handle leak" line per outstanding group at MPI_Finalize.
#
# Login-node variant: 3 ranks, oversubscribed, short runs. Run it from the
# repository root, which is where the binary expects the relative .so paths:
#
#     ./validation/test_mpi_requests.sh
#
# Environment overrides:
#     NP=3        number of ranks
#     FULL=1      use inputs/bbob_validate.xml unmodified (30 BBOB functions x
#                 2 runs x 3 s) instead of the single-function derivative
#     WORK_DIR    where inputs, logs and outputs are written
#
# Exits 1 if any run leaks a handle, returns a non-zero code, or fails to
# produce the probe's own evidence: one summary line per rank, every rank with
# posted>0 and overflow=0. Those last three assertions are what stops the test
# from passing on a run where the probe never loaded.
#

set -u

ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT" || exit 1
# Open MPI's session directory on node-local disk, not under a TMPDIR on Lustre
# (validation/ompi_session_dir.sh says why).
# shellcheck disable=SC1091
. "$ROOT/validation/ompi_session_dir.sh"

BIN=bin/paralleltestbed_CORE
NP=${NP:-3}
FULL=${FULL:-0}
MPI_BIN=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin
# default: a dated folder under $LUSTRE/lib_hpcopt_runs where $LUSTRE is set
# (FT3: run files stay on the shared file system), else under TMPDIR or /tmp
if [ -n "${LUSTRE:-}" ]; then
    WORK=${WORK_DIR:-$LUSTRE/lib_hpcopt_runs/$(date +%F)/mpi_requests.$$}
else
    WORK=${WORK_DIR:-${TMPDIR:-/tmp}/hpcopt_mpi_requests.$$}
fi

# mpirun is not on PATH under a plain ssh login shell; the python runtime the
# benchmarks dlopen lives outside the module tree.
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:${LD_LIBRARY_PATH:-}

# This prepend must run BEFORE env_vars_export.sh is sourced, not after. The
# binary under test links whatever OpenMPI env_vars_export.sh's
# "module load openmpi/..." currently puts on PATH -- that is the ground
# truth (checked below with ldd against mpirun's resolved path), not this
# hardcoded fallback. Prepending here first only guarantees mpirun/mpicc
# resolve to *some* OpenMPI if the module load below fails outright; on a
# normal run the module load still executes afterwards and prepends its own
# bin/ ahead of this one, so whichever OpenMPI the module loads is what
# actually gets used, matching what the binary links. A previous fix round
# moved this prepend to *after* the source line to route around
# mpi_request_probe.c failing to compile under that module's mpicc
# ("unknown type name 'ptrdiff_t'") -- that pinned mpirun/orted to this
# hardcoded 4.0.5 tree even after the binary was rebuilt against a different
# OpenMPI, silently mixing two installations. The real bug was the probe's
# missing #include <stddef.h> (fixed in mpi_request_probe.c); the ordering
# is restored here now that the probe compiles under either module.
export PATH=$MPI_BIN:$PATH

if ! command -v module >/dev/null 2>&1; then
    echo "FAIL: 'module' command not found; cannot source env_vars_export.sh"
    exit 1
fi
ENV_LOG=$(mktemp)
# shellcheck disable=SC1091
if ! source env_vars_export.sh >"$ENV_LOG" 2>&1; then
    echo "FAIL: env_vars_export.sh exited non-zero (a 'module load' failed?); output:"
    cat "$ENV_LOG"
    rm -f "$ENV_LOG"
    exit 1
fi
rm -f "$ENV_LOG"

for tool in mpirun mpicc; do
    if ! command -v $tool >/dev/null 2>&1; then
        echo "FAIL: $tool not found. Load: module load cesga/2020 gcc openmpi/4.0.5_ft3"
        exit 1
    fi
done
if [ ! -x "$BIN" ]; then
    echo "FAIL: $BIN not built"
    exit 1
fi

# The binary must be launched with the same OpenMPI install it links, or
# mpirun/orted from one install manage a process running another install's
# MPI runtime. Compare the prefix ldd resolves libmpi.so to against the
# prefix mpirun resolves to (both are "<prefix>/lib/..." and
# "<prefix>/bin/mpirun" under the same openmpi/<version>_ft3 directory).
BIN_LIBMPI=$(ldd "$BIN" 2>/dev/null | awk '/libmpi\.so/ {print $3; exit}')
MPIRUN_PATH=$(command -v mpirun)
echo "   binary links libmpi from : ${BIN_LIBMPI:-<not found>}"
echo "   mpirun resolves to       : $MPIRUN_PATH"
echo "   session directory base   : ${OMPI_MCA_orte_tmpdir_base:-<unset>} ($OMPI_TMPDIR_ORIGIN)"
if [ -z "$BIN_LIBMPI" ]; then
    echo "FAIL: could not find libmpi.so in \`ldd $BIN\` output"
    exit 1
fi
BIN_MPI_PREFIX=$(dirname "$(dirname "$BIN_LIBMPI")")
MPIRUN_PREFIX=$(dirname "$(dirname "$MPIRUN_PATH")")
if [ "$BIN_MPI_PREFIX" != "$MPIRUN_PREFIX" ]; then
    echo "FAIL: OpenMPI mismatch -- $BIN links $BIN_MPI_PREFIX"
    echo "      but mpirun on PATH resolves under $MPIRUN_PREFIX."
    echo "      Launching with a different OpenMPI than the binary links mixes"
    echo "      installations (mismatched mpirun/orted <-> libmpi.so.40)."
    exit 1
fi

mkdir -p "$WORK" || exit 1

PROBE=$WORK/mpi_request_probe.so
echo "== building the request probe =="
mpicc -O2 -fPIC -shared -o "$PROBE" validation/mpi_request_probe.c
if [ $? -ne 0 ]; then
    echo "FAIL: could not build validation/mpi_request_probe.c"
    exit 1
fi

# ---------------------------------------------------------------- inputs ----
# saCeSS drives asynchinitmasterandwindows_ / masterupdatesolutionslaves_ /
# adaptationsendmaster_ / sendslaveadaptsignal_ /
# destroyasynchinitmasterandwindows_ (tags 150 and 155).
SACESS_IN=$WORK/sacess_mpi_requests.xml
if [ "$FULL" = "1" ]; then
    cp inputs/bbob_validate.xml "$SACESS_IN"
else
    # One BBOB function instead of the whole suite; n_run stays at 2 so the
    # constructor/destructor pair runs more than once in a single process.
    sed -e 's#<typebench> noiseBBOB_suite </typebench>#<typebench> noiselessBBOB </typebench>#' \
        -e 's#<id> 101 </id>#<id> 1 </id>#' \
        inputs/bbob_validate.xml > "$SACESS_IN"
    # A silent no-op here would run the whole 30-function suite under the name
    # of the quick variant, so the substitutions have to be seen to bite.
    if cmp -s "$SACESS_IN" inputs/bbob_validate.xml; then
        echo "FAIL: the sed that shortens inputs/bbob_validate.xml changed nothing."
        echo "      The <typebench>/<id> tags it looks for are no longer there;"
        echo "      update the patterns above (or run with FULL=1)."
        exit 1
    fi
fi

# aCeSS_dist drives asynchinitasynchronousvars_ / sendbestsolutiondist_ /
# returnwindowvaluesdist_ / destroyasynchvars_ (the tag 100 ring).
ACESS_IN=$WORK/acess_dist_mpi_requests.xml
sed 's#<method name="[^"]*">#<method name="aCeSS_dist">#' \
    validation/mpi_requests_cess.xml > "$ACESS_IN"

# ------------------------------------------------------------------ run -----
STATUS=0

run_case() {
    name=$1
    input=$2
    out=$WORK/out_$name
    log=$WORK/$name.log
    err=$WORK/$name.err

    rm -rf "$out"
    mkdir -p "$out"
    echo
    echo "== $name =="
    echo "   input : $input"
    LD_PRELOAD=$PROBE timeout 600 mpirun --oversubscribe -np "$NP" \
        --mca mpi_show_handle_leaks 1 \
        "$BIN" "$input" "$out/" > "$log" 2> "$err"
    rc=$?

    leaks=$(grep -c "handle leak" "$err")
    # The probe prints exactly one summary line per rank:
    #   MPI-PROBE rank <r>: posted=<n> released=<n> outstanding=<n> overflow=<n>
    # Zero leak lines means nothing on its own -- a run where LD_PRELOAD failed,
    # where the binary never reached the cooperative layer, or where the probe
    # table overflowed produces zero of them too. Assert the signal is there.
    # Anchored to the "MPI-PROBE rank ..." summary lines only, so a
    # coincidental "posted=0" or "overflow=1" elsewhere in the run's stderr
    # (application output, a library warning, ...) cannot be mistaken for the
    # probe's own accounting.
    summary_lines=$(grep "MPI-PROBE rank [0-9]*: posted=" "$err")
    probes=$(printf '%s\n' "$summary_lines" | grep -c "MPI-PROBE rank [0-9]*: posted=")
    zero_posted=$(printf '%s\n' "$summary_lines" | grep -o "posted=[0-9]*" | awk -F= '$2 == 0' | wc -l)
    bad_overflow=$(printf '%s\n' "$summary_lines" | grep -o "overflow=[0-9]*" | awk -F= '$2 != 0' | wc -l)

    echo "   rc    : $rc"
    echo "   probe summary lines : $probes (expected $NP)"
    echo "   handle leak lines : $leaks"
    grep "MPI-PROBE" "$err" | sed 's/^/   /'

    fail=0
    if [ "$rc" -ne 0 ]; then
        echo "   FAIL: non-zero exit code (see $err)"
        fail=1
    fi
    if [ "$probes" -ne "$NP" ]; then
        echo "   FAIL: $probes per-rank MPI-PROBE summary line(s), expected $NP."
        echo "         The LD_PRELOAD request probe did not report for every rank,"
        echo "         so the zero leak count above proves nothing (see $err)."
        fail=1
    fi
    if [ "$zero_posted" -ne 0 ]; then
        echo "   FAIL: $zero_posted rank(s) report posted=0."
        echo "         That rank posted no non-blocking request at all, so the run"
        echo "         did not exercise the cooperative layer this test is about."
        fail=1
    fi
    if [ "$bad_overflow" -ne 0 ]; then
        echo "   FAIL: $bad_overflow rank(s) report overflow!=0."
        echo "         The probe's request table filled up and dropped entries, so its"
        echo "         accounting is incomplete and a zero leak count is not a proof."
        fail=1
    fi
    if [ "$leaks" -ne 0 ]; then
        echo "   FAIL: $leaks outstanding MPI request group(s) at MPI_Finalize"
        fail=1
    fi
    if [ "$fail" -eq 0 ]; then
        echo "   PASS"
    else
        STATUS=1
    fi
}

run_case sacess "$SACESS_IN"
run_case acess_dist "$ACESS_IN"

echo
if [ "$STATUS" -eq 0 ]; then
    echo "TEST MPI REQUESTS: PASS"
else
    echo "TEST MPI REQUESTS: FAIL"
fi
exit $STATUS
