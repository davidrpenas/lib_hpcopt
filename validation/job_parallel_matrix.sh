#!/bin/bash
#SBATCH -J p6mtx
#SBATCH -p short
#SBATCH -t 00:20:00
#SBATCH -N 1
#SBATCH -n 3
#SBATCH --mem-per-cpu=2G
#
# Phase-6 parallel matrix: run ONE cooperative method on ONE rank layout and
# leave behind everything validation/collect_parallel_matrix.py needs to turn
# the run directory into a row of the evidence table.
#
# The #SBATCH block above carries only the queue etiquette that never changes
# (short partition, 2G per cpu, 20 min wall). The geometry is
# NOT in it: SLURM reads #SBATCH before any variable expansion, so -N/-n cannot
# be driven from P6_NODES/P6_NTASKS. Pass the geometry twice -- once to sbatch
# so the allocation is right, once in the environment so this script knows what
# it was meant to get -- and the script cross-checks the two and refuses to run
# a layout that is not the one asked for. That check is the whole point: a
# silent fallback to 1 node is exactly the failure phase 6 exists to rule out.
#
#   sbatch -N 2 -n 6 --ntasks-per-node=3 \
#          --export=ALL,P6_METHOD=saCeSS,P6_NODES=2,P6_TPN=3,P6_NTASKS=6,P6_PROBE=1,P6_BIN=$LUSTRE/lib_hpcopt/bin/CORE_p6_<tag> \
#          validation/job_parallel_matrix.sh
#
# --ntasks-per-node is NOT optional. -N 2 -n 6 alone lets SLURM place 5+1, and
# "2 nodes, 6 tasks" would still be true of that allocation; SLURM_NNODES and
# SLURM_NTASKS cannot tell the two apart. The geometry a layout names is only
# proven by counting the ranks that actually landed on each host, so this script
# also checks hostlist.txt against P6_TPN (or, for P6_DIST=arbitrary, against
# the hostfile it generated) and exits 3 on a mismatch -- see check_geometry.
#
# P6_ARB and --export: sbatch splits --export on commas, so P6_ARB=4,2 arrives
# as P6_ARB=4 wherever it sits in the list (quoting does not help -- the shell
# is not the thing that splits it). Either export P6_ARB in the submitting shell
# and let --export=ALL carry it, or write it with ':' -- P6_ARB=4:2 -- which
# this script normalises back to commas.
#
# Login-node dry run (no SLURM_JOB_ID): mpirun --oversubscribe is used instead
# of srun, the hostname census degrades to the login host, and the geometry
# cross-check is skipped because there is no allocation to check against.
#
#   P6_NTASKS=3 P6_BIN=... P6_INPUT=... P6_LAYOUT=dryrun ./validation/job_parallel_matrix.sh
#
# ---------------------------------------------------------------- interface --
#   P6_METHOD    saCeSS      cooperative method; substituted into <method name="">
#   P6_NODES     1           nodes the layout asks for (checked against SLURM_NNODES)
#   P6_TPN       <derived>   tasks per node; default P6_NTASKS/P6_NODES
#   P6_NTASKS    3           total ranks (checked against SLURM_NTASKS)
#   P6_DIST      block       block | cyclic | arbitrary (arbitrary writes SLURM_HOSTFILE)
#   P6_ARB       <derived>   arbitrary only: comma list of per-node rank counts,
#                            e.g. "4,2" for an uneven 2-node layout, or "4:2"
#                            (':' and '+' are accepted and normalised to ','
#                            so the value survives sbatch --export). Must sum to
#                            P6_NTASKS and have P6_NODES entries. Default: P6_TPN
#                            repeated P6_NODES times (i.e. an even split).
#   P6_BIN       (required)  pinned binary; never bin/paralleltestbed_CORE
#   P6_INPUT     inputs/bbob_validate.xml   template, copied and seeded into $OUT/input.xml
#   P6_PROBE     0           1 = LD_PRELOAD the MPI request probe (srun runs only)
#   P6_OUT       <derived>   run directory; default $LUSTRE/lib_hpcopt_runs/$P6_DATE/p6/$P6_LAYOUT/$P6_METHOD
#   P6_DATE      2026-09-14  date component of the default P6_OUT
#   P6_LAYOUT    <derived>   layout label and directory name; default ${P6_NODES}nx${P6_TPN}
#   P6_SEED      12345       inserted as <seed> so runs are reproducible
#   P6_NRUN      ""          override <n_run> in the copied input (empty = leave alone)
#   P6_MAXTIME   ""          override <maxtime>  (empty = leave alone)
#   P6_MAXEVAL   ""          override <maxevaluation> (empty = leave alone)
#   P6_TYPEBENCH ""          override <typebench> (empty = leave alone)
#   P6_ID        ""          override <id>, the function id used by the
#                            single-function forms (empty = leave alone). The
#                            ranges are checked in C and are NOT the same:
#                            noiselessBBOB 1-24, noiseBBOB 101-130. Switching
#                            P6_TYPEBENCH to noiselessBBOB without moving <id>
#                            off 101 exits 15 ("Incorrect ID ... Range 1-24").
#   P6_ASAN      0           1 = record in meta.txt that this is an ASan binary,
#                            so the collector reports the ASan column instead of n/a
#
# NOTE on "2 functions": the BBOB suite range is hard-coded in C
# (bbob_suite_f_start/bbob_suite_f_end in src/setup_benchmarks_HPC.c: 101..130
# for noiseBBOB_suite, 1..24 for noiselessBBOB_suite). No input file can ask for
# a subset. Shorten a run with P6_NRUN / P6_MAXTIME / P6_MAXEVAL, or switch
# P6_TYPEBENCH to the single-function form (noiselessBBOB / noiseBBOB), which
# runs only the function named by <id> (set P6_ID to a value inside that
# form's range).
#
# ------------------------------------------------------------------ outputs --
#   $OUT/input.xml     the seeded input actually run
#   $OUT/meta.txt      key=value record of the whole interface, read by the collector
#   $OUT/hostlist.txt  `srun hostname | sort | uniq -c` (the layout census),
#                      checked against the layout: meta.txt gets
#                      geometry=ok|MISMATCH and the script exits 3 on MISMATCH
#   $OUT/hostfile.txt  the generated SLURM_HOSTFILE (P6_DIST=arbitrary only)
#   $OUT/stdout.log    binary stdout: TOTAL EVALUATIONS / TOTAL TIME TO REACH VTR
#   $OUT/stderr.log    binary stderr: MPI errors, MPI-PROBE lines, ASan reports
#   $OUT/rc.txt        the launcher exit code, on its own line
#   $OUT/wall.txt      wall seconds of the launch, on its own line
#   $OUT/run/          the benchmark output tree (p<f>/run<NN>/logfile_id*, results.h5)
#
set -u

ROOT=${P6_ROOT:-$LUSTRE/lib_hpcopt}
cd "$ROOT" || { echo "FAIL: cannot cd to $ROOT"; exit 2; }
# The login-node dry run launches mpirun: Open MPI's session directory on
# node-local disk, not under a TMPDIR on Lustre. Inside a SLURM job the helper
# changes nothing (validation/ompi_session_dir.sh says why).
# shellcheck disable=SC1091
. "$ROOT/validation/ompi_session_dir.sh"

P6_METHOD=${P6_METHOD:-saCeSS}
P6_NODES=${P6_NODES:-1}
P6_NTASKS=${P6_NTASKS:-3}
P6_TPN=${P6_TPN:-$(( (P6_NTASKS + P6_NODES - 1) / P6_NODES ))}
P6_DIST=${P6_DIST:-block}
P6_INPUT=${P6_INPUT:-inputs/bbob_validate.xml}
P6_PROBE=${P6_PROBE:-0}
P6_DATE=${P6_DATE:-2026-09-14}
P6_LAYOUT=${P6_LAYOUT:-${P6_NODES}nx${P6_TPN}}
P6_SEED=${P6_SEED:-12345}
P6_NRUN=${P6_NRUN:-}
P6_MAXTIME=${P6_MAXTIME:-}
P6_MAXEVAL=${P6_MAXEVAL:-}
P6_TYPEBENCH=${P6_TYPEBENCH:-}
P6_ID=${P6_ID:-}
P6_ASAN=${P6_ASAN:-0}
P6_ARB=${P6_ARB:-}
OUT=${P6_OUT:-$LUSTRE/lib_hpcopt_runs/$P6_DATE/p6/$P6_LAYOUT/$P6_METHOD}

# sbatch's --export splits on commas, so an uneven layout cannot be passed as
# P6_ARB=4,2 on that line at all (it arrives as P6_ARB=4 plus a stray name "2",
# last position or not). ':' and '+' are accepted as separators and normalised
# here so the value survives the trip.
P6_ARB=$(printf '%s' "$P6_ARB" | tr ':+' ',,')

# --------------------------------------------------- geometry of the census --
# hostlist.txt is `srun hostname | sort | uniq -c`: one "<count> <host>" line
# per distinct host. That census, and only that census, says where the ranks
# actually ran. Compare it with what the layout named:
#   block|cyclic   P6_NODES hosts, every one of them carrying exactly P6_TPN
#   arbitrary      the census reproduces the generated hostfile, host for host
# In both cases the total must be P6_NTASKS.
#
#   check_geometry <census-file> [<hostfile>]   -> 0 ok, 3 mismatch
#   GEOM_MSG holds the verdict either way.
GEOM_MSG=""
check_geometry() {
    geo_census=$1
    geo_hf=${2:-}
    if [ ! -s "$geo_census" ]; then
        GEOM_MSG="MISMATCH: no census ($geo_census is missing or empty)"
        return 3
    fi
    geo_hosts=0
    geo_total=0
    while read -r geo_c geo_h; do
        case "$geo_c" in ''|*[!0-9]*) continue ;; esac
        [ -n "$geo_h" ] || continue
        geo_hosts=$((geo_hosts + 1))
        geo_total=$((geo_total + geo_c))
    done < "$geo_census"
    if [ "$geo_hosts" = "0" ]; then
        GEOM_MSG="MISMATCH: no '<count> <host>' line in $geo_census"
        return 3
    fi
    if [ "$geo_total" != "$P6_NTASKS" ]; then
        GEOM_MSG="MISMATCH: census counts $geo_total rank(s), layout says $P6_NTASKS"
        return 3
    fi
    if [ "$P6_DIST" = "arbitrary" ]; then
        if [ -z "$geo_hf" ] || [ ! -s "$geo_hf" ]; then
            GEOM_MSG="MISMATCH: P6_DIST=arbitrary but no hostfile to check the census against"
            return 3
        fi
        # The hostfile names nodes the way SLURM does (scontrol show
        # hostnames: a rack-style name) and the census names them the way the
        # ranks do (hostname: another one). The two namespaces do not match and the mapping
        # is per rack, not a formula, so the per-host counts -- sorted, as a
        # multiset -- are the strongest thing the census can be held to: the
        # number of hosts and how many ranks landed on each, which is exactly
        # what an uneven layout claims. A wrong split (4+1 asked, 3+2 placed)
        # still fails here; only the names go unchecked.
        geo_want=$(sort "$geo_hf" | uniq -c | awk '{print $1}' | sort -n | tr '\n' ' ')
        geo_got=$(awk 'NF==2 && $1 ~ /^[0-9]+$/ {print $1}' "$geo_census" | sort -n | tr '\n' ' ')
        if [ "$geo_want" != "$geo_got" ]; then
            GEOM_MSG="MISMATCH: census ranks-per-host [$geo_got] does not match hostfile [$geo_want] -- srun ignored SLURM_HOSTFILE"
            return 3
        fi
        GEOM_MSG="ok: $geo_hosts host(s), $geo_total rank(s), arbitrary $P6_ARB, ranks-per-host [$geo_got] (matched by shape: hostfile and census use different node namespaces)"
        return 0
    fi
    if [ "$geo_hosts" != "$P6_NODES" ]; then
        GEOM_MSG="MISMATCH: census has $geo_hosts distinct host(s), layout says $P6_NODES"
        return 3
    fi
    geo_bad=""
    while read -r geo_c geo_h; do
        case "$geo_c" in ''|*[!0-9]*) continue ;; esac
        [ -n "$geo_h" ] || continue
        [ "$geo_c" = "$P6_TPN" ] || geo_bad="${geo_bad:+$geo_bad }$geo_h:$geo_c"
    done < "$geo_census"
    if [ -n "$geo_bad" ]; then
        GEOM_MSG="MISMATCH: expected $P6_TPN rank(s) per host, got $geo_bad (pass --ntasks-per-node=$P6_TPN to sbatch)"
        return 3
    fi
    GEOM_MSG="ok: ${geo_hosts}x${P6_TPN} = $geo_total rank(s)"
    return 0
}

# Self-test hook: check a census file and exit, without an allocation, a binary
# or a run. Exists so the geometry check -- and its exit 3 -- can be exercised
# on the login node against a hand-written census.
#
#   P6_NODES=2 P6_TPN=3 P6_NTASKS=6 \
#       bash validation/job_parallel_matrix.sh --check-geometry census.txt [hostfile]
if [ "${1:-}" = "--check-geometry" ]; then
    check_geometry "${2:?usage: --check-geometry <census-file> [<hostfile>]}" "${3:-}"
    geo_rc=$?
    echo "geometry=$GEOM_MSG"
    exit $geo_rc
fi

BIN=${P6_BIN:?set P6_BIN to a pinned copy of the binary (never bin/paralleltestbed_CORE)}
# The live build product is refused in code, not only in the comment above it:
# the shared tree may be rebuilt while these jobs sit in the queue, so a
# run that named it would not be evidence about any particular commit.
case "$(basename "$BIN")" in
    paralleltestbed_CORE)
        echo "FAIL: P6_BIN=$BIN is the live build product of the shared tree."
        echo "      Every queued phase-6 run must name a PINNED copy"
        echo "      (bin/CORE_phase5_gate, bin/CORE_p6_<tag>, ...) so that the"
        echo "      evidence is about one binary."
        exit 2 ;;
esac
case "$P6_DIST" in
    block|cyclic|arbitrary) ;;
    *) echo "FAIL: P6_DIST=$P6_DIST is not block|cyclic|arbitrary"; exit 2 ;;
esac
[ -x "$BIN" ] || { echo "FAIL: P6_BIN=$BIN is not an executable"; exit 2; }
[ -f "$P6_INPUT" ] || { echo "FAIL: P6_INPUT=$P6_INPUT does not exist"; exit 2; }

mkdir -p "$OUT/run" || exit 2

# ------------------------------------------------------------ environment ----
# Order matters and is the same as validation/job_phase1_gate.sh: prepend the
# openmpi/4.0.5_ft3 bin FIRST, then let env_vars_export.sh do its own module
# loads on top. The python runtime the benchmarks dlopen lives outside the
# module tree, hence the explicit LD_LIBRARY_PATH.
export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
cd "$ROOT" && source env_vars_export.sh
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:${LD_LIBRARY_PATH:-}

# ------------------------------------------------- geometry cross-check ------
IN_SLURM=0
[ -n "${SLURM_JOB_ID:-}" ] && IN_SLURM=1
if [ "$IN_SLURM" = "1" ]; then
    got_n=${SLURM_NNODES:-${SLURM_JOB_NUM_NODES:-0}}
    got_t=${SLURM_NTASKS:-0}
    if [ "$got_n" != "$P6_NODES" ] || [ "$got_t" != "$P6_NTASKS" ]; then
        echo "FAIL: allocation is ${got_n} node(s) x ${got_t} task(s) but the layout asks"
        echo "      for ${P6_NODES} x ${P6_NTASKS}. Pass the same geometry to sbatch:"
        echo "      sbatch -N $P6_NODES -n $P6_NTASKS --export=ALL,... $0"
        exit 2
    fi
fi

# -------------------------------------------------------------- the input ----
CFG=$OUT/input.xml
sed -e "s#<method name=\"[^\"]*\">#<method name=\"$P6_METHOD\">#" \
    -e "s#<verbose>#<seed> $P6_SEED </seed>\n        <verbose>#" "$P6_INPUT" > "$CFG"
grep -q "<seed>" "$CFG" || { echo "FAIL: seed not inserted into $CFG"; exit 2; }
grep -q "<method name=\"$P6_METHOD\">" "$CFG" || { echo "FAIL: method not substituted"; exit 2; }
# Each override below is checked for having bitten: a sed that silently matches
# nothing would run the full-length input under the name of the short one.
apply() { # apply <tag> <value>
    [ -z "$2" ] && return 0
    sed -i -e "s#<$1>[^<]*</$1>#<$1> $2 </$1>#" "$CFG"
    grep -q "<$1> $2 </$1>" "$CFG" || { echo "FAIL: <$1> override did not apply to $CFG"; exit 2; }
}
apply n_run "$P6_NRUN"
apply maxtime "$P6_MAXTIME"
apply maxevaluation "$P6_MAXEVAL"
apply typebench "$P6_TYPEBENCH"
apply id "$P6_ID"

# -------------------------------------------------------------- the probe ----
PROBE=$ROOT/validation/mpi_request_probe.so
if [ "$P6_PROBE" = "1" ]; then
    [ -f "$PROBE" ] || mpicc -O2 -fPIC -shared -o "$PROBE" validation/mpi_request_probe.c
    [ -f "$PROBE" ] || { echo "FAIL: could not build $PROBE"; exit 2; }
fi

# ------------------------------------------------------- the rank layout -----
# SLURM_HOSTFILE is one hostname per task, in task order. It is the only way to
# express an uneven layout (4 ranks here, 2 there), and it needs
# --distribution=arbitrary to be honoured.
HOSTFILE=$OUT/hostfile.txt
DIST_ARG="--distribution=$P6_DIST"
if [ "$P6_DIST" = "arbitrary" ]; then
    if [ "$IN_SLURM" != "1" ]; then
        echo "FAIL: P6_DIST=arbitrary needs a SLURM allocation to read node names from"
        exit 2
    fi
    if [ -z "$P6_ARB" ]; then
        k=0
        while [ "$k" -lt "$P6_NODES" ]; do
            P6_ARB="${P6_ARB:+$P6_ARB,}$P6_TPN"
            k=$((k+1))
        done
    fi
    NODELIST=$(scontrol show hostnames "$SLURM_JOB_NODELIST")
    n_nodes=$(printf '%s\n' "$NODELIST" | wc -l)
    n_counts=$(printf '%s\n' "$P6_ARB" | tr ',' '\n' | wc -l)
    if [ "$n_counts" != "$n_nodes" ]; then
        echo "FAIL: P6_ARB=$P6_ARB has $n_counts entries but the allocation has $n_nodes node(s)"
        exit 2
    fi
    : > "$HOSTFILE"
    i=1
    total=0
    for h in $NODELIST; do
        c=$(printf '%s' "$P6_ARB" | cut -d, -f$i)
        j=0
        while [ "$j" -lt "$c" ]; do echo "$h" >> "$HOSTFILE"; j=$((j+1)); done
        total=$((total + c))
        i=$((i+1))
    done
    if [ "$total" != "$P6_NTASKS" ]; then
        echo "FAIL: P6_ARB=$P6_ARB sums to $total but P6_NTASKS=$P6_NTASKS"
        exit 2
    fi
    export SLURM_HOSTFILE=$HOSTFILE
    echo "== SLURM_HOSTFILE ($P6_ARB) =="
    cat "$HOSTFILE"
fi

# ---------------------------------------------------------- meta for the collector
{
    echo "method=$P6_METHOD"
    echo "layout=$P6_LAYOUT"
    echo "nodes=$P6_NODES"
    echo "tasks_per_node=$P6_TPN"
    echo "ntasks=$P6_NTASKS"
    echo "dist=$P6_DIST"
    echo "arb=$P6_ARB"
    echo "bin=$BIN"
    echo "input=$P6_INPUT"
    echo "typebench=$P6_TYPEBENCH"
    echo "id=$P6_ID"
    echo "n_run=$P6_NRUN"
    echo "maxtime=$P6_MAXTIME"
    echo "maxevaluation=$P6_MAXEVAL"
    echo "probe=$P6_PROBE"
    echo "asan=$P6_ASAN"
    echo "seed=$P6_SEED"
    echo "slurm_job_id=${SLURM_JOB_ID:-none}"
    echo "launcher=$([ "$IN_SLURM" = "1" ] && echo srun || echo mpirun)"
    # THE ALLOCATION, WHICH IS NOT THE SAME THING AS WHERE THE RANKS RAN.
    # On a login run there is no allocation and $(hostname) is the SUBMIT
    # HOST, which this line used to report as the nodelist -- evidence for
    # a claim about a layout that it cannot support. The census below
    # (nodes_census=, from `srun hostname | sort | uniq -c`) is what says
    # where the ranks actually ran; this line is kept because for a queued
    # job it names the allocation the census must agree with.
    echo "nodelist_alloc=${SLURM_JOB_NODELIST:-none (login run, submitted from $(hostname))}"
} > "$OUT/meta.txt"

# ------------------------------------------------------------ the census -----
# Printed first, and kept, because "it ran on two nodes" is a claim that needs
# its own evidence separate from the run's own output.
echo "== rank census =="
if [ "$IN_SLURM" = "1" ]; then
    srun $DIST_ARG hostname | sort | uniq -c | tee "$OUT/hostlist.txt"
else
    mpirun --oversubscribe -np "$P6_NTASKS" hostname | sort | uniq -c | tee "$OUT/hostlist.txt"
fi

check_geometry "$OUT/hostlist.txt" "$HOSTFILE"
geom_rc=$?
if [ "$geom_rc" = "0" ]; then
    echo "geometry=ok" >> "$OUT/meta.txt"
else
    echo "geometry=MISMATCH" >> "$OUT/meta.txt"
fi
echo "geometry_detail=$GEOM_MSG" >> "$OUT/meta.txt"
# WHERE THE RANKS REALLY RAN, from the census and not from SLURM's idea of
# the allocation. Written after hostlist.txt exists, which is why it is here
# and not in the meta.txt block above.
echo "nodes_census=$(awk '{ printf "%s%s:%s", (NR>1 ? "," : ""), $2, $1 } END { print "" }' "$OUT/hostlist.txt")" >> "$OUT/meta.txt"
echo "geometry: $GEOM_MSG"
if [ "$geom_rc" != "0" ]; then
    echo "FAIL: the allocation did not place the ranks the way layout $P6_LAYOUT names."
    echo "      Refusing to run: the result would be filed as evidence for a layout"
    echo "      it was not produced on."
    # rc.txt / wall.txt are written anyway so the collector reports a failed row
    # instead of skipping the directory as not-a-run.
    echo "3" > "$OUT/rc.txt"
    echo "0" > "$OUT/wall.txt"
    exit 3
fi

# ----------------------------------------------------------------- the run ---
echo "== run: $P6_METHOD $P6_LAYOUT ($P6_NTASKS ranks, dist=$P6_DIST, probe=$P6_PROBE) =="
t0=$(date +%s)
if [ "$IN_SLURM" = "1" ]; then
    # LD_PRELOAD goes to the job step's environment, never onto srun itself:
    # preloading an MPI shim into srun makes srun the thing being instrumented.
    if [ "$P6_PROBE" = "1" ]; then
        srun $DIST_ARG --export=ALL,LD_PRELOAD=$PROBE "$BIN" "$CFG" "$OUT/run/" \
            > "$OUT/stdout.log" 2> "$OUT/stderr.log"
    else
        srun $DIST_ARG "$BIN" "$CFG" "$OUT/run/" \
            > "$OUT/stdout.log" 2> "$OUT/stderr.log"
    fi
else
    # Login-node dry run. mpirun is not a job step, so the probe (when asked
    # for) is exported the ordinary way.
    if [ "$P6_PROBE" = "1" ]; then
        LD_PRELOAD=$PROBE mpirun --oversubscribe -np "$P6_NTASKS" "$BIN" "$CFG" "$OUT/run/" \
            > "$OUT/stdout.log" 2> "$OUT/stderr.log"
    else
        mpirun --oversubscribe -np "$P6_NTASKS" "$BIN" "$CFG" "$OUT/run/" \
            > "$OUT/stdout.log" 2> "$OUT/stderr.log"
    fi
fi
rc=$?
t1=$(date +%s)
echo "$rc" > "$OUT/rc.txt"
echo "$((t1 - t0))" > "$OUT/wall.txt"

echo "rc=$rc  wall=$((t1 - t0))s  out=$OUT"
echo "results.h5 count: $(find "$OUT/run" -name results.h5 | wc -l)"
echo "MPI errors: $(grep -c 'MPI_ERR' "$OUT/stderr.log")"
grep 'MPI-PROBE rank' "$OUT/stderr.log"
exit $rc
