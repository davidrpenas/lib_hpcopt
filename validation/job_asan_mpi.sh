#!/bin/bash
#SBATCH -J asanmpi
#SBATCH -p short
#SBATCH -N 2
#SBATCH -n 4
#SBATCH --ntasks-per-node=2
#SBATCH --mem-per-cpu=8G
#SBATCH -t 01:00:00
#SBATCH -o validation/logs/asanmpi_%j.out
#SBATCH -e validation/logs/asanmpi_%j.err
#
# Task 6.7 -- AddressSanitizer/LeakSanitizer over MPI, two nodes, four ranks.
#
# 6.6 sanitized the sequential routes. Every cooperative method exits ERROR[32]
# in a build without MPI2, so nothing 6.6 ran said anything about the migration
# buffers, the tag-200 drain or the per-solve MPI teardown. This job is the
# other half: the SAME ASan flags, but the DEFAULT gnu-mpi toolchain, run under
# srun across two nodes so that the ranks really are in different address
# spaces on different hosts.
#
# WHERE THE BINARY COMES FROM. Not from the shared checkout -- other jobs or
# users may rebuild it while this one waits, and an ASan build needs its own CFLAGS and a full clean.
# It is built in the tree COPY $TREE (the same copy 6.6 used; the Lustre inode
# quota forbids a second one) and PINNED as $TREE/bin/CORE_asan_mpi, a name no
# Makefile rule touches: `clean` removes $(PROG)* = bin/paralleltestbed_CORE*
# and `veryclean` removes bin/paralleltestbed_*, so the pinned copy survives the
# `make clean` that drops the objects after the build.
#
# WHY ONE ASan LOG PER RANK. ASAN_OPTIONS is read once per process and srun
# gives every rank the same environment, so a single log_path would mix four
# reports into files distinguished only by pid -- and pids are per-node, so two
# ranks on two hosts can collide. Each rank is therefore launched through a
# one-line wrapper that folds $SLURM_PROCID into log_path before exec'ing the
# binary. The wrapper is the only way to get a per-rank value into a variable
# the runtime reads before main().
#
# WHY NO LD_PRELOAD. The binary is instrumented itself and links libasan.so.6
# first (`ldd` shows it at the head of the list), so there is nothing to
# preload. If the runtime ever complains that it does not come first, the run
# is repeated once with verify_asan_link_order=0 and the fact is recorded --
# the plain form is always tried first.
#
# WHY THE INPUT IS NOT LENGTHENED. inputs/bbob_validate.xml is already the short
# form: maxtime 3 s, n_run 2. The BBOB suite range is hard-coded in C
# (noiseBBOB_suite = 101..130, src/setup_benchmarks_HPC.c), so a run is always
# 30 functions x n_run solves -- 60 per method, 180 for the three. The sibling
# 1nx6 run of this same input took 350 s uninstrumented; ASan multiplies the
# per-solve overhead, not the wall-clock maxtime, so ~10 min per method is the
# expectation and three fit the hour. Raising maxtime to 30 s would make the
# arithmetic 30x2x30 = 1800 s per method = 90 min for the three, which does not
# fit any 1 h wall. Sixty short solves exercise the per-solve MPI paths -- the
# thing this task is about -- far more often than two long ones would. The
# <parallelization> block is left exactly as shipped so that a finding is a
# finding about the shipped cooperative configuration.
#
# AN EMPTY LEAK FIELD IS NEVER "CLEAN". 6.6 5.2 found that LeakSanitizer writes
# no report at all on a node whose yama ptrace_scope is not 0. So this script
# never prints an empty leaked_bytes: it prints which of three states produced
# it (LSAN_DIED / ASAN_ABORTED_FIRST / NO_REPORT) and how it decided.
#
# Usage:  sbatch -N 2 -n 4 --ntasks-per-node=2 --mem-per-cpu=8G -t 01:00:00 \
#                -p short validation/job_asan_mpi.sh
#         sbatch ... validation/job_asan_mpi.sh saCeSS      # only these methods
#
# PROBE MODE (HPCOPT_ASAN_PROBE=1): one solve of one function instead of the
# 60-solve suite -- <typebench> noiseBBOB, <n_run> 1. It exists to answer, by
# measurement rather than inference, whether LeakSanitizer works on a named
# node; pin it with `sbatch -w <node>`:
#
#   sbatch -N 1 -n 2 --ntasks-per-node=2 -w <node> --mem-per-cpu=8G \
#          -t 00:15:00 -p short \
#          --export=ALL,HPCOPT_ASAN_PROBE=1 validation/job_asan_mpi.sh saCeSS
#
# Override with HPCOPT_ASAN_TREE / HPCOPT_ASAN_EVID / HPCOPT_ASAN_INPUT.
set -u

TREE=${HPCOPT_ASAN_TREE:-$LUSTRE/lib_hpcopt_runs/2026-09-14/tree_asan}
EVID=${HPCOPT_ASAN_EVID:-$LUSTRE/lib_hpcopt_runs/2026-09-14/p6/asan_mpi}
# HPCOPT_ASAN_BIN exists for the diagnostic builds (e.g. the same ASan flags
# plus -fcheck=bounds, pinned as bin/CORE_asan_mpi_bounds): the evidence binary
# must stay byte-identical to the one whose md5 the report quotes.
BIN=${HPCOPT_ASAN_BIN:-$TREE/bin/CORE_asan_mpi}
INPUT=${HPCOPT_ASAN_INPUT:-inputs/bbob_validate.xml}
PROBE=${HPCOPT_ASAN_PROBE:-0}
LIGHT=${HPCOPT_ASAN_LIGHT:-0}
JOB=${SLURM_JOB_ID:-local}
NTASKS=${SLURM_NTASKS:-4}
NNODES=${SLURM_NNODES:-${SLURM_JOB_NUM_NODES:-2}}
TPN=${SLURM_NTASKS_PER_NODE:-$(( (NTASKS + NNODES - 1) / NNODES ))}
# A method that hangs must not eat the budget of the two after it. 900 s is
# about 1.5x the expected 60-solve wall; a run killed by it loses its ASan
# report (SIGKILL leaves none), which is recorded rather than read as clean.
PER_METHOD_TIMEOUT=${HPCOPT_ASAN_TIMEOUT:-900}

mkdir -p "$EVID" || exit 2
LOG=$EVID/job_${JOB}.log
: > "$LOG"
exec >>"$LOG" 2>&1

echo "host=$(hostname)  job=$JOB  date=$(date -Is)"
echo "nodelist=${SLURM_JOB_NODELIST:-none}  nnodes=$NNODES  ntasks=$NTASKS  tpn=$TPN  probe=$PROBE"
echo "tree=$TREE"
echo "binary=$BIN"

cd "$TREE" || exit 2

# Same order as validation/job_parallel_matrix.sh and job_phase1_gate.sh:
# the openmpi bin goes on PATH first, then env_vars_export.sh does its own
# module loads on top.
export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
source env_vars_export.sh
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:${LD_LIBRARY_PATH:-}
# The brief's transport pinning: no UCX, no shared-memory BTL games across the
# two nodes, so what the ranks do is plain TCP and the ob1 PML.
export OMPI_MCA_btl=self,tcp
export OMPI_MCA_pml=ob1
# ASan reserves a ~20 TB shadow mapping; a virtual-size ulimit aborts it before
# main(). The cgroup RSS limit from --mem-per-cpu is unaffected.
ulimit -v unlimited 2>/dev/null || true
S=$(command -v llvm-symbolizer || true)
[ -n "$S" ] && export ASAN_SYMBOLIZER_PATH=$S
echo "symbolizer=${S:-none}"
echo "mpirun=$(command -v mpirun)  ompi=$(mpirun --version 2>/dev/null | head -1)"

if [ ! -x "$BIN" ]; then
    echo "FATAL: no ASan MPI binary at $BIN"
    exit 3
fi
echo "md5=$(md5sum "$BIN" | cut -d" " -f1)"
echo "asan_symbols=$(nm "$BIN" 2>/dev/null | grep -c __asan)"
echo "libasan=$(ldd "$BIN" 2>/dev/null | grep -i asan | tr -s " ")"

if [ -z "${SLURM_JOB_ID:-}" ]; then
    echo "FATAL: this job needs a SLURM allocation (srun is the launcher)."
    exit 3
fi

# ---------------------------------------------------------------- geometry --
# "It ran on two nodes" is a claim that needs its own evidence: count the ranks
# that actually landed on each host rather than trusting SLURM_NNODES, which is
# also 2 for a 3+1 placement.
echo "== rank census =="
srun --distribution=block hostname | sort | uniq -c | tee "$EVID/hostlist_${JOB}.txt"
HOSTS=$(awk 'NF==2 && $1 ~ /^[0-9]+$/' "$EVID/hostlist_${JOB}.txt" | wc -l)
TOTAL=$(awk 'NF==2 && $1 ~ /^[0-9]+$/ {s+=$1} END{print s+0}' "$EVID/hostlist_${JOB}.txt")
BAD=$(awk -v t="$TPN" 'NF==2 && $1 ~ /^[0-9]+$/ && $1 != t {print $2":"$1}' "$EVID/hostlist_${JOB}.txt")
echo "geometry: hosts=$HOSTS total=$TOTAL per_host_expected=$TPN bad=[${BAD:-none}]"
if [ "$HOSTS" != "$NNODES" ] || [ "$TOTAL" != "$NTASKS" ] || [ -n "$BAD" ]; then
    echo "FATAL: the allocation did not place ${NNODES}x${TPN}; refusing to file this"
    echo "       as multi-node evidence."
    exit 3
fi

# ------------------------------------------------------------ ptrace_scope --
# LeakSanitizer stops the world with ptrace. Where yama ptrace_scope is not 0 it
# dies with "LeakSanitizer has encountered a fatal error" and writes NO report
# at all -- which reads exactly like a run that leaked nothing (6.6 5.2). It is
# NOT uniform across ft3 compute nodes, and a two-node job can straddle a node
# where it works and one where it does not, so it is recorded PER HOST.
srun --distribution=block bash -c 'echo "$(hostname) rank=$SLURM_PROCID ptrace_scope=$(cat /proc/sys/kernel/yama/ptrace_scope 2>/dev/null || echo unknown)"' \
    | sort | tee "$EVID/ptrace_scope_${JOB}.txt"
PTS_BAD=$(grep -c -v "ptrace_scope=0" "$EVID/ptrace_scope_${JOB}.txt" || true)
if [ "$PTS_BAD" != "0" ]; then
    echo "WARNING: $PTS_BAD rank(s) are on a node where LeakSanitizer cannot stop"
    echo "WARNING: the world. For those ranks the leak totals below are ABSENT,"
    echo "WARNING: not zero. Read every rank together with its ptrace_scope line."
fi

export LSAN_OPTIONS="suppressions=$TREE/validation/lsan.supp"

# ------------------------------------------------------------- the wrapper --
# Folds the rank id into log_path. $ASAN_DIR and $ASAN_EXTRA are exported by the
# loop below; everything else is the brief's ASAN_OPTIONS verbatim.
# One wrapper per job id: two jobs sharing $EVID (the two-node campaign and a
# pinned probe) would otherwise truncate the same file while the other job is
# exec()ing it.
# exitcode=0 is not cosmetic. AddressSanitizer exits 1 when LeakSanitizer finds
# anything, and LeakSanitizer exits 1 when it cannot ptrace; srun then tears the
# whole step down, so the ranks that had not yet finished their leak check are
# SIGKILLed and write nothing. That is what produced the "NO ASan log file at
# all" rows in the first campaign: not four silent ranks, one loud one and three
# killed. With exitcode=0 every rank reaches its own report. The consequence is
# that the step's rc no longer says anything about sanitizer findings -- the
# per-rank counts below are the only place errors are read from, which is why
# they are counted out of the log files and not inferred from rc.
WRAP=$EVID/rank_wrapper_${JOB}.sh
cat > "$WRAP" <<'EOF'
#!/bin/bash
export ASAN_OPTIONS="detect_leaks=1:log_path=${ASAN_DIR}/asan_rank${SLURM_PROCID}:abort_on_error=0:exitcode=0${ASAN_EXTRA}"
exec "$@"
EOF
chmod +x "$WRAP"

METHODS="saCeSS aCeSS_dist coshade"
[ $# -gt 0 ] && METHODS="$*"

for M in $METHODS; do
    # NEVER rm -rf a previous method directory: a rerun after a fix must not
    # destroy the evidence that caused the rerun. One directory per job id.
    OUT=$EVID/${M}_${JOB}
    mkdir -p "$OUT/asan" "$OUT/run" || exit 2
    CFG=$OUT/input.xml
    # Only the method name is substituted. Everything else -- maxtime 3, n_run 2,
    # the whole <parallelization> block -- is the shipped input, on purpose.
    sed -e "s#<method name=\"[^\"]*\">#<method name=\"$M\">#" "$TREE/$INPUT" > "$CFG"
    grep -q "<method name=\"$M\">" "$CFG" || { echo "FAIL: method $M not substituted"; exit 2; }
    if [ "$PROBE" = "1" ]; then
        # Single-function form: one solve, seconds not minutes. <id> 101 is
        # inside the noiseBBOB range (101..130); the suite range is hard-coded
        # in C and cannot be subset any other way.
        sed -i -e "s#<typebench>[^<]*</typebench>#<typebench> noiseBBOB </typebench>#" \
               -e "s#<n_run>[^<]*</n_run>#<n_run> 1 </n_run>#" \
               -e "s#<id>[^<]*</id>#<id> 101 </id>#" "$CFG"
        grep -q "<typebench> noiseBBOB </typebench>" "$CFG" || { echo "FAIL: probe typebench did not apply"; exit 2; }
    fi
    if [ "$LIGHT" = "1" ]; then
        # Turn the per-solve CSV/HDF5 writers off. This is NOT a default: it
        # exists because $LUSTRE reached its 240 000-inode HARD quota during the
        # first campaign (the writers put ~20 files per solve per rank on disk,
        # ~1 200 inodes for one 60-solve method at 4 ranks, and a write that
        # fails on quota is not a run this task can report). What 6.7 is about
        # is the cooperative MPI paths; the output writers were sanitized
        # sequentially in 6.6, whose leak table is where matlab_plot_file and
        # friends are accounted. Say so in the log rather than leave the reader
        # to infer why output.c does not appear in the stacks below.
        sed -i -e "s#<output>[^<]*</output>#<output> 0 </output>#" \
               -e "s#<hdf5_output>[^<]*</hdf5_output>#<hdf5_output> 0 </hdf5_output>#" "$CFG"
        echo "NOTE: LIGHT=1 -- <output> and <hdf5_output> forced to 0 (inode quota);"
        echo "NOTE: the output-writer allocations of 6.6 cannot appear in this run."
    fi

    echo "=================================================================="
    echo "METHOD $M  input=$INPUT  ranks=$NTASKS on $NNODES node(s)  probe=$PROBE"
    grep -oE "<typebench>[^<]*</typebench>|<id>[^<]*</id>|<maxtime>[^<]*</maxtime>|<n_run>[^<]*</n_run>|<method name=\"[^\"]*\">|<solver>[^<]*</solver>" "$CFG" | tr "\n" " "
    echo

    export ASAN_DIR=$OUT/asan
    export ASAN_EXTRA=""
    T0=$SECONDS
    timeout $PER_METHOD_TIMEOUT srun --distribution=block --export=ALL \
        "$WRAP" "$BIN" "$CFG" "$OUT/run/" > "$OUT/stdout.log" 2> "$OUT/stderr.log"
    RC=$?

    # The runtime refuses to start if it thinks it is not first in the link
    # order. The plain form is tried first, always; only a real complaint
    # triggers the documented workaround, and the retry says so out loud.
    if grep -qi "ASan runtime does not come first\|verify_asan_link_order" "$OUT/stderr.log" 2>/dev/null; then
        echo "NOTE: the ASan runtime complained about link order; retrying once"
        echo "NOTE: with verify_asan_link_order=0 (recorded, not hidden)."
        cp "$OUT/stderr.log" "$OUT/stderr.link_order_complaint.log"
        mv "$ASAN_DIR" "$OUT/asan_link_order_attempt" 2>/dev/null
        mkdir -p "$ASAN_DIR"
        export ASAN_EXTRA=":verify_asan_link_order=0"
        T0=$SECONDS
        timeout $PER_METHOD_TIMEOUT srun --distribution=block --export=ALL \
            "$WRAP" "$BIN" "$CFG" "$OUT/run/" > "$OUT/stdout.log" 2> "$OUT/stderr.log"
        RC=$?
    fi

    WALL=$((SECONDS-T0))
    echo "$RC" > "$OUT/rc.txt"
    echo "$WALL" > "$OUT/wall.txt"
    echo "rc=$RC  wall=${WALL}s  asan_extra='${ASAN_EXTRA}'"
    [ "$RC" = "124" ] && echo "WARNING: killed by the ${PER_METHOD_TIMEOUT}s guard -- SIGKILL leaves NO ASan report"

    # --------------------------------------------------------- per rank ------
    # An empty leak total has three causes and they are not the same fact, so
    # the field is never left blank:
    #   LSAN_DIED          LeakSanitizer could not ptrace (yama), no report
    #   ASAN_ABORTED_FIRST an ASan error ended the process before the leak check
    #   NO_REPORT          neither -- killed, or the check never ran; NOT zero
    for r in $(seq 0 $((NTASKS-1))); do
        F=$(ls "$ASAN_DIR"/asan_rank${r}.* 2>/dev/null | head -1)
        PTS=$(grep "rank=$r " "$EVID/ptrace_scope_${JOB}.txt" 2>/dev/null | grep -oE "ptrace_scope=[0-9a-z]+" | head -1)
        if [ -z "$F" ]; then
            echo "rank=$r  ${PTS:-ptrace_scope=?}  NO ASan log file at all -> leaked_bytes=NO_REPORT (not zero)"
            continue
        fi
        ERRS=$(grep -c "ERROR: AddressSanitizer" "$F" || true)
        FATAL=$(grep -c "LeakSanitizer has encountered a fatal error" "$F" || true)
        BYTES=$(grep -oE "SUMMARY: AddressSanitizer: [0-9]+ byte" "$F" | grep -oE "[0-9]+" | head -1)
        # FRAMES FROM OUR OWN SOURCE. The pattern used to require a LEADING
        # SLASH -- "/src/" -- and the Makefile compiles with relative paths
        # ("gcc ... src/main_file.c"), so that is the file name ASan records
        # and the frames read "#1 0x5952bd in main src/main_file.c:166".
        # Nothing matched and this column printed 0 on every rank of every
        # route, which reads as "no frame of ours is in any leak" -- the
        # opposite of the truth. Re-derived over the archived asan_mpi_fix
        # logs with the pattern below: 76 frames a rank on the twelve ranks
        # that produced a report, 0 on the three that produced none.
        # The [ /] keeps an unrelated absolute path such as /usr/src/ from
        # counting while still matching a frame that carries a full path.
        OURS=$(grep -cE "^    #[0-9]+ .*[ /](src/|benchmarks/python/)" "$F" || true)
        if [ -z "$BYTES" ]; then
            if [ "$FATAL" != "0" ]; then BYTES="LSAN_DIED"
            elif [ "$ERRS" != "0" ]; then BYTES="ASAN_ABORTED_FIRST"
            else BYTES="NO_REPORT"; fi
        fi
        echo "rank=$r  ${PTS:-ptrace_scope=?}  file=$(basename "$F")  asan_errors=$ERRS  lsan_fatal=$FATAL  leaked_bytes=$BYTES  frames_in_src=$OURS"
    done
    # Same three-state rule applied to the merged stderr, which is where a
    # report lands if log_path could not be created at all.
    echo "stderr: asan_errors=$(grep -c 'ERROR: AddressSanitizer' "$OUT/stderr.log" || true)  lsan_fatal=$(grep -c 'LeakSanitizer has encountered a fatal error' "$OUT/stderr.log" || true)  MPI_ERR=$(grep -c 'MPI_ERR' "$OUT/stderr.log" || true)"
    echo "solves written: $(find "$OUT/run" -maxdepth 2 -type d -name 'run*' 2>/dev/null | wc -l)"
done

echo "=================================================================="
echo "DONE $(date -Is)"
