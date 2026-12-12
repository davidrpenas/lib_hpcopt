#!/bin/bash
#SBATCH -J fidesccmp
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --mem-per-cpu=4G
#SBATCH -t 00:45:00
#
# fides against fidesc and fides.gn against fidesc.gn, on ONE pinned binary, on
# the problem set and with the settings of the earlier fides-cpp measurement
# campaign, which this job repeats:
#   nist  the 27 NIST problems x both official start points x both spaces, one
#         --localsolve-nist search each, <evalmax> 5000 and 60 s;
#         4 solvers -> 432 searches, one process.
#   ss    ScatterSearch + the solver for 600 s, <evalmax> = 10 nvar,
#         <maxevaluation> 1e10, <vtr> -1e100, <log_scale> 1 with <log_search> 0
#         and 1, seeds 20260901 and 20260902, the template's <n1>/<n2>/<balance>,
#         HPCOPT_CHECK_BOX=1, HDF5 output, one process per run, on
#         VEP P1, P2, P4, PEtab PLANG 3.0.0, 3.1.0, 4.0.0 and BioPreDyn B2, B4,
#         B6. VEP P3 is not in the set: it is P1's problem, and the earlier
#         campaign measured P1, P2, P4. 9 problems x 4 solvers x 2 seeds x 2 spaces = 144 runs, 8 per
#         array task, 18 tasks. A task holds one problem and one pair (fides and
#         fidesc, or fides.gn and fidesc.gn), so the two halves of a comparison
#         share a node.
# A measurement, not a gate: validation/collect_fidesc_compare.py turns the run
# folder into its comparison tables.
#
# Modes. Every mode but mkcase reads the tree and the binary from
# <run folder>/meta.env, which prepare writes; sbatch runs a COPY of this file,
# so nothing is found relative to it.
#   bash validation/job_fidesc_compare.sh prepare <pinned binary> <run folder>
#        from the root of the tree the binary was built from: checks the inode
#        count, the binary (a pinned copy bin/CORE_fidesc_*, gnu-seq: ScatterSearch
#        is refused by the MPI build with ERROR[31]) and the folder (must not
#        exist), then writes meta.env, the 144 inputs, cases.txt and slurm/.
#   sbatch -o <run folder>/slurm/ss_%A_%a.out -e <run folder>/slurm/ss_%A_%a.out \
#          --array=1-18 validation/job_fidesc_compare.sh ss <run folder>
#   sbatch -n 1 -t 01:00:00 -o <run folder>/slurm/nist_%j.out -e <run folder>/slurm/nist_%j.out \
#          validation/job_fidesc_compare.sh nist <run folder>
#   bash validation/job_fidesc_compare.sh mkcase <template> <out> <solver> <maxtime> <seed> <log_search> <evalmax>
#        one input derived from a shipped template (as the earlier campaign
#        derived them, method ScatterSearch); validation/check_fidesc_bindings.sh uses it too.
# HPCOPT_INODE_STOP (default 230000) is the Lustre inode count at or above which
# prepare, ss and nist refuse to start: the project's soft limit is 200000 and
# the hard limit 240000 (`myquota`).
set -u

MAXT=600
SEEDS="20260901 20260902"
PAIRS="fides:fidesc fides.gn:fidesc.gn"
# name | template | nvar (the earlier campaign's matrix)
PROBLEMS=(
  "VEP1|inputs/Python_P1.xml|85"
  "VEP2|inputs/Python_P2.xml|85"
  "VEP4|inputs/Python_P4.xml|85"
  "PL300|inputs/PEtab_PL_v3_0_0_SACESS.xml|143"
  "PL310|inputs/PEtab_PL_v3_1_0_SACESS.xml|158"
  "PL400|inputs/PEtab_PL_v4_0_0_SACESS.xml|294"
  "B2|inputs/AMIGO/TEMPLATE_B2_SACESS.xml|116"
  "B4|inputs/AMIGO/TEMPLATE_B4_SACESS.xml|117"
  "B6|inputs/AMIGO/TEMPLATE_B6_SACESS.xml|37"
)
PER_TASK=8

die() { echo "FATAL: $*"; exit 2; }

quota_files() {
    /usr/bin/lfs quota -q -p "$(id -u)" "${HPCOPT_LUSTRE_MOUNT:-$LUSTRE}" 2>/dev/null | tr -s ' \n' '  ' | awk '{print $6}' | tr -d '*'
}

check_quota() {
    local f stop=${HPCOPT_INODE_STOP:-230000}
    f=$(quota_files)
    case "$f" in
        ''|*[!0-9]*) echo "FATAL: could not read the Lustre inode count (/usr/bin/lfs quota -q -p $(id -u))"; exit 3 ;;
    esac
    if [ "$f" -ge "$stop" ]; then
        echo "FATAL: Lustre inode count $f >= $stop: pack finished run folders (tgz in place) first"
        exit 3
    fi
    echo "lustre inodes: $f (stop at $stop, hard limit 240000)"
}

# The binary's runtime, as validation/run_all_tests.sh load_binary_env sets it.
load_bin_env() {
    export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
    module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl >/dev/null 2>&1
    set +u
    # shellcheck disable=SC1091
    . ./env_vars_export.sh >/dev/null 2>&1
    set -u
    export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:${LD_LIBRARY_PATH:-}
    export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    unset HPCOPT_HDF5 HPCOPT_JSON HPCOPT_CHECK_BOX HPCOPT_SHADE_NP0 HPCOPT_ANYTIME_ALL NL2SOL_DIAG NL2SOL_TRACE
}

# mkcase TEMPLATE OUT SOLVER MAXTIME SEED LOGSEARCH EVALMAX: the earlier campaign's derivation, method ScatterSearch.
mkcase() {
    local TMPL=$1 OUT=$2 SOLVER=$3 MT=$4 SEED=$5 LOGS=$6 EVMAX=$7 must
    mkdir -p "$(dirname "$OUT")"
    sed -e "s#<output>[^<]*</output>#<output> 0 </output>#" \
        -e "s#<log_scale>[^<]*</log_scale>#<log_scale> 1 </log_scale>\n        <log_search> $LOGS </log_search>#" \
        -e "s#<local_search>[^<]*</local_search>#<local_search> 1 </local_search>#" \
        -e "s#<maxevaluation>[^<]*</maxevaluation>#<maxevaluation> 1e10 </maxevaluation>#" \
        -e "s#<maxtime>[^<]*</maxtime>#<maxtime> $MT </maxtime>#" \
        -e "s#<vtr>[^<]*</vtr>#<vtr> -1e100 </vtr>#" \
        -e "s#<method name=\"[^\"]*\">#<method name=\"ScatterSearch\">#" \
        -e "s#<solver>[^<]*</solver>#<solver> $SOLVER </solver>#" \
        -e "s#<evalmax>[^<]*</evalmax>#<evalmax> $EVMAX </evalmax>#" \
        -e "s#<verbose>#<seed> $SEED </seed>\n        <hdf5_output> 1 </hdf5_output>\n        <logfile> 0 </logfile>\n        <verbose>#" \
        "$TMPL" > "$OUT" || die "cannot write $OUT"
    for must in "<output> 0 </output>" "<log_search> $LOGS </log_search>" "<local_search> 1 </local_search>" \
                "<maxtime> $MT </maxtime>" "<vtr> -1e100 </vtr>" "<method name=\"ScatterSearch\">" \
                "<solver> $SOLVER </solver>" "<evalmax> $EVMAX </evalmax>" "<seed> $SEED </seed>" \
                "<hdf5_output> 1 </hdf5_output>" "<logfile> 0 </logfile>"; do
        grep -qF "$must" "$OUT" || die "$OUT lacks: $must"
    done
    [ "$(grep -c "<log_search>" "$OUT")" -eq 1 ] || die "$OUT: not exactly one <log_search>"
    [ "$(grep -c "<seed>" "$OUT")" -eq 1 ] || die "$OUT: not exactly one <seed>"
}

read_meta() {
    local OUT=$1
    [ -f "$OUT/meta.env" ] || die "$OUT/meta.env is missing: run prepare first"
    # shellcheck disable=SC1090
    . "$OUT/meta.env"
    cd "$TREE" || die "cannot cd to $TREE"
    [ "$(md5sum < "$BIN" | cut -c1-32)" = "$BIN_MD5" ] || die "$BIN is not the binary prepare pinned (md5 $BIN_MD5)"
}

prepare() {
    local BIN=$1 OUT=$2 TREE P NAME TMPL NV pair SV SD LS n
    [ -f validation/run_all_tests.sh ] || die "run prepare from the root of the tree the binary was built from"
    TREE=$(pwd)
    case "$(basename "$BIN")" in
        CORE_fidesc_*) ;;
        *) die "$BIN is not a pinned copy (bin/CORE_fidesc_<what>_<sha>): pin it first" ;;
    esac
    [ -x "$BIN" ] || die "$BIN is not executable"
    BIN=$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")
    ldd "$BIN" | grep -q libmpi && die "$BIN is an MPI build: ScatterSearch needs the gnu-seq build"
    [ -e "$OUT" ] && die "$OUT exists: a run folder is written once"
    check_quota
    mkdir -p "$OUT/inputs" "$OUT/runs" "$OUT/slurm" "$OUT/nist" || die "cannot create $OUT"
    OUT=$(cd "$OUT" && pwd)
    {
        echo "TREE=$TREE"
        echo "BIN=$BIN"
        echo "BIN_MD5=$(md5sum < "$BIN" | cut -c1-32)"
        echo "TREE_SHA=$(git -C "$TREE" rev-parse HEAD)"
        # The commit the binary was built from, as its pin name says
        # (bin/CORE_fidesc_<what>_<sha>); TREE_SHA is only the tree the inputs come from.
        bsha=${BIN##*_}
        printf '%s' "$bsha" | grep -qxE '[0-9a-f]{7,40}' || bsha=unknown
        echo "BIN_SHA=$bsha"
        echo "OUT=$OUT"
        echo "PREPARED=$(date -Is)"
    } > "$OUT/meta.env"
    : > "$OUT/cases.txt"
    n=0
    for P in "${PROBLEMS[@]}"; do
        IFS='|' read -r NAME TMPL NV <<< "$P"
        if [ ! -f "$TMPL" ] && [ "${NAME#PL}" != "$NAME" ]; then
            # the public snapshot of this repository has no PLANG run configurations
            [ "${HPCOPT_SUITE_REQUIRE_ALL:-0}" = 1 ] && die "PLANG problems not in this tree ($TMPL is missing), and HPCOPT_SUITE_REQUIRE_ALL=1"
            echo "SKIP: PLANG problems not in this tree ($TMPL is missing): no $NAME cases"
            [ -n "${HPCOPT_SUITE_SKIPS:-}" ] && echo "part PLANG problems" >> "$HPCOPT_SUITE_SKIPS"
            continue
        fi
        [ -f "$TMPL" ] || die "no template $TMPL in $TREE"
        for pair in $PAIRS; do
            for SV in "${pair%%:*}" "${pair##*:}"; do
                for SD in $SEEDS; do
                    for LS in 0 1; do
                        c=${NAME}_${SV}_s${SD}_$([ "$LS" = 1 ] && echo log || echo n)
                        mkcase "$TMPL" "$OUT/inputs/$c.xml" "$SV" "$MAXT" "$SD" "$LS" $((10 * NV))
                        echo "$c|$OUT/inputs/$c.xml|$OUT/runs/$c" >> "$OUT/cases.txt"
                        n=$((n + 1))
                    done
                done
            done
        done
    done
    echo "prepared $n cases in $OUT/cases.txt ($(( (n + PER_TASK - 1) / PER_TASK )) array tasks of $PER_TASK)"
    cat "$OUT/meta.env"
}

run_case() {
    local NAME=$1 INPUT=$2 RD=$3 T0 T1 rc
    mkdir -p "$RD/run"
    T0=$(date +%s.%N)
    HPCOPT_CHECK_BOX=1 timeout $((MAXT + 1200)) srun -n 1 -N 1 --exact stdbuf -oL -eL \
        "$BIN" "$INPUT" "$RD/run/" > "$RD/stdout.log" 2> "$RD/stderr.log"
    rc=$?
    T1=$(date +%s.%N)
    echo "name=$NAME rc=$rc wall=$(awk -v a="$T0" -v b="$T1" 'BEGIN { printf "%.1f", b - a }') md5=$BIN_MD5 bin=$BIN input=$INPUT host=$(hostname) end=$(date +%FT%T)" > "$RD/status"
    cat "$RD/status"
}

ss_task() {
    local OUT=$1 k first last L NAME INPUT RD pids=()
    read_meta "$OUT"
    check_quota
    load_bin_env
    k=${SLURM_ARRAY_TASK_ID:?ss runs as an array task: sbatch --array=1-18}
    first=$(( (k - 1) * PER_TASK + 1 )); last=$(( k * PER_TASK ))
    echo "job=${SLURM_JOB_ID:-none} task=$k cases=$first..$last host=$(hostname) start=$(date -Is)"
    echo "openblas: $(ldd "$BIN" | awk '/libopenblas/ { print $3 }' | xargs readlink -f)"
    mapfile -t LINES < <(sed -n "${first},${last}p" "$OUT/cases.txt")
    [ "${#LINES[@]}" -gt 0 ] || die "task $k has no cases"
    for L in "${LINES[@]}"; do
        IFS='|' read -r NAME INPUT RD <<< "$L"
        run_case "$NAME" "$INPUT" "$RD" &
        pids+=($!)
        sleep 1
    done
    for p in "${pids[@]}"; do wait "$p"; done
    echo "task=$k done end=$(date -Is)"
}

nist_sweep() {
    local OUT=$1 N id sv st lg log rc line ex t0 t1
    read_meta "$OUT"
    check_quota
    load_bin_env
    N=$OUT/nist
    mkdir -p "$N/logs"
    echo "job=${SLURM_JOB_ID:-none} host=$(hostname) start=$(date -Is) bin=$BIN md5=$BIN_MD5" > "$N/meta.txt"
    : > "$N/lsnist.txt"
    for id in $(seq 1 27); do
        for sv in fides fidesc fides.gn fidesc.gn; do
            for st in 1 2; do
                for lg in 0 1; do
                    log=$N/logs/${id}_${sv}_s${st}_l${lg}.log
                    t0=$(date +%s.%N)
                    timeout 120 "$BIN" --localsolve-nist "$sv" "$id" "$st" "$lg" 5000 60 > "$log" 2>&1
                    rc=$?
                    t1=$(date +%s.%N)
                    line=$(grep -a '^LSNIST' "$log" | tail -1)
                    ex=$(grep -a -E '^fidesc? gn=' "$log" | tail -1)
                    [ -n "$line" ] || line="LSNIST id=$id solver=$sv start=$st log=$lg MISSING"
                    echo "$line rc=$rc wall=$(awk -v a="$t0" -v b="$t1" 'BEGIN { printf "%.3f", b - a }') | $ex" >> "$N/lsnist.txt"
                done
            done
        done
    done
    echo "end=$(date -Is)" >> "$N/meta.txt"
    echo "$(wc -l < "$N/lsnist.txt") searches in $N/lsnist.txt"
}

MODE=${1:-}
case "$MODE" in
    prepare) [ $# -eq 3 ] || die "usage: prepare <pinned binary> <run folder>"; prepare "$2" "$3" ;;
    ss)      [ $# -eq 2 ] || die "usage: ss <run folder>"; ss_task "$2" ;;
    nist)    [ $# -eq 2 ] || die "usage: nist <run folder>"; nist_sweep "$2" ;;
    mkcase)  [ $# -eq 8 ] || die "usage: mkcase <template> <out> <solver> <maxtime> <seed> <log_search> <evalmax>"
             mkcase "$2" "$3" "$4" "$5" "$6" "$7" "$8" ;;
    *)       die "usage: job_fidesc_compare.sh prepare|ss|nist|mkcase ... (see the header)" ;;
esac
