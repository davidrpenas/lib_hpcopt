#!/bin/bash
# Records the replay fixtures and proves each one before keeping it.
#   record_fixtures.sh <recorder mpi> <recorder seq> <work dir>
# For each of seven short seeded runs: run the RECORDING binary (task 5), replay
# the trace through this tree's output.c, require check_fidelity.py to find the
# replay byte-identical to the run, then gzip the trace into
# validation/replay/traces/<name>/ and write the head digests. A fixture that is
# not faithful is not kept. Binary environment for the runs; the python steps
# switch to the gate environment in subshells. Each recorded run starts in its
# own directory under <work dir> holding only links to lib/ and benchmarks/,
# and must leave nothing else there (an output path resolved against the
# working directory would be a defect, and would not be in the trace's root).
set -u
RMPI=${1:?recorder mpi}; RSEQ=${2:?recorder seq}; WORK=${3:?work dir}
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../.." && pwd); TR=$HERE/traces
# Open MPI's session directory on node-local disk, not under a TMPDIR on Lustre
# (validation/ompi_session_dir.sh says why).
# shellcheck disable=SC1091
. "$ROOT/validation/ompi_session_dir.sh"
mkdir -p "$WORK/bin" "$TR" || exit 2
bash "$HERE/build_replayers.sh" "$WORK/bin" head || { echo "FATAL: replayers did not build"; exit 1; }
FAIL=0
# name method build nproc maxtime maxeval vtr verbose func pair ("-": <solver> dhc)
# (sacess3 gets a budget past its first adaptation signal, ~10500 evaluations;
# coshade3 is time-bounded past its first adaptation decision, ~0.12 s, so the
# COSHADE adapt lines and hyper-gantt rows are recorded. The saCeSS master never
# adapts on BBOB f1 in these runs: its printers are unit-tested in block 1y.)
while read -r N M B NP T E V VB FN PAIR; do
    d=$WORK/$N; rm -rf "$d"; mkdir -p "$d/cwd"
    ln -s "$ROOT/lib" "$d/cwd/lib"; ln -s "$ROOT/benchmarks" "$d/cwd/benchmarks"
    # dim 10, where the fixtures were recorded: at dim 4 hyper and saCDE used to
    # never finish (one rank spun in the donor draw of
    # combine_differential_evolution; fixed, see block 1de of run_all_tests.sh)
    bash "$ROOT/validation/manifest/make_input.sh" "$M" "$T" "$E" "$V" "$VB" 1 0 0 1 10 "$FN" "$PAIR" > "$d/in.xml"
    # the head replay goes straight where check_digests.py --write reads it
    R=$WORK/headbase/$N/out; rm -rf "$WORK/headbase/$N"; mkdir -p "$WORK/headbase/$N"
    if [ "$B" = mpi ]; then
        ( cd "$d/cwd" && HPCOPT_OUTPUT_TRACE=$d/trace timeout 600 mpirun -x HPCOPT_OUTPUT_TRACE -np "$NP" --oversubscribe \
              "$RMPI" "$d/in.xml" "$d/out" ) < /dev/null > "$d/stdout" 2> "$d/stderr"
        rc=$?
        mpirun -np "$NP" --oversubscribe "$WORK/bin/replay_head_mpi" "$d/trace" "$R" < /dev/null > /dev/null 2>&1
    else
        ( cd "$d/cwd" && HPCOPT_OUTPUT_TRACE=$d/trace timeout 600 "$RSEQ" "$d/in.xml" "$d/out" ) < /dev/null > "$d/stdout" 2> "$d/stderr"
        rc=$?
        "$WORK/bin/replay_head_seq" "$d/trace" "$R" < /dev/null > /dev/null 2>&1
    fi
    [ "$rc" -eq 0 ] || { echo "FAIL: $N: the recorded run came back rc=$rc"; FAIL=1; continue; }
    left=$(cd "$d/cwd" && ls -A | tr '\n' ' ')
    [ "$left" = "benchmarks lib " ] || { echo "FAIL: $N wrote into its working directory: $left"; FAIL=1; continue; }
    if ( module purge; module load cesga/2020 gcc python/3.10.8 >/dev/null 2>&1
         python3 "$HERE/check_fidelity.py" "$d/out" "$R" "$d/stdout" ); then
        rm -rf "$TR/$N"; mkdir -p "$TR/$N"
        for f in "$d"/trace.rank*; do gzip -9 -n -c "$f" > "$TR/$N/$(basename "$f").gz"; done
        [ "$B" = mpi ] && : > "$TR/$N/mpi"
        echo "ok  : $N kept ($(du -ch "$TR/$N"/*.gz | tail -1 | cut -f1))"
    else
        echo "FAIL: $N: the head replay is not the run (see above); not kept"; FAIL=1
    fi
done <<'FIXTURES'
sacess3 saCeSS mpi 3 1e10 30000 -1e30 1 1 -
cess3 CeSS mpi 3 3 1e12 -1e30 0 1 -
acess3 aCeSS_dist mpi 3 1e10 4000 -1e30 0 1 -
hyper3 hyper mpi 3 1e10 4000 -1e30 0 1 -
coshade3 coshade mpi 3 0.6 1e12 -1e30 0 15 dhc,nlopt.SBPLX
ess_seq ScatterSearch seq 1 5 1e12 80.48 1 1 -
shade_seq shade seq 1 1e10 3000 -1e30 1 1 dhc,nlopt.SBPLX
FIXTURES
( module purge; module load cesga/2020 gcc python/3.10.8 >/dev/null 2>&1
  python3 "$HERE/check_digests.py" "$WORK/headbase" "$TR" --write ) || FAIL=1
exit $FAIL
