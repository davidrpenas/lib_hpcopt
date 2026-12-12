#!/bin/bash
# --dump-config: the measuring instrument for the XML/JSON parity work.
#
# The binary prints the FULLY PARSED configuration as sorted key=value lines and
# exits, so two inputs that claim to say the same thing can be compared by
# diffing two dumps instead of by comparing two runs. This test does not check
# that the numbers are right -- nothing here knows what "right" is -- it checks
# the three properties the instrument has to have before anything can be
# measured with it:
#
#   1. it reads the configuration and prints it (typebench, dim, lb, ub);
#   2. it is a FUNCTION of the input: the same file twice gives byte-identical
#      output, so a diff between two dumps only ever shows configuration;
#   3. it inherits the parser's exit codes, so an input the parser rejects is
#      not silently dumped as an empty or half-filled configuration.
#
# It also runs WITHOUT mpirun on purpose. The dispatch sits before MPI_Init in
# main_file.c, and a dump that needed the launcher could not be used from a
# plain shell loop over a directory of inputs, which is what it exists for.
#
# Usage: bash validation/test_dump_config.sh    (needs the CORE binary and its
#                                                runtime environment)
# Exit 0 iff every assertion passes.
set -uo pipefail
cd "$(dirname "$0")/.."     # repo root: bin/paralleltestbed_CORE is linked
                            # against ./lib/misqp/gnu/libmisqp.so, a DT_NEEDED
                            # entry with a slash, so the loader resolves it
                            # relative to the CURRENT DIRECTORY and nowhere else.
FAIL=0
# $HPCOPT_BIN overrides which binary is measured -- the CMake build's
# bin/paralleltestbed_CORE_cmake, a pinned bin/CORE_*. Default unchanged.
BIN=${HPCOPT_BIN:-./bin/paralleltestbed_CORE}
IN=inputs/bbob_validate.xml

if [ ! -x "$BIN" ]; then
    echo "SKIP: $BIN not built"
    exit 0
fi
if [ ! -f "$IN" ]; then
    echo "FAIL: $IN is missing"
    exit 1
fi

D=$(mktemp -d)
trap 'rm -rf "$D"' EXIT

# ---- 1. the mode exists, runs without mpirun, and succeeds -----------------
"$BIN" --dump-config "$IN" > "$D/dump1" 2> "$D/err1"
rc=$?
if [ "$rc" -eq 127 ]; then
    echo "SKIP: rc=127, the binary could not be loaded (missing shared library)"
    sed -n '1,3p' "$D/err1" | sed 's/^/      /'
    exit 0
fi
# A SEQUENTIAL build (no MPI) refuses saCeSS, the method of $IN, with ERROR[32]
# before it prints anything. The instrument is then measured on the same input
# under ScatterSearch, which that build runs; nothing below depends on the
# method, so the assertions are the same on both builds.
if [ "$rc" -eq 32 ]; then
    sed 's/<method name="saCeSS">/<method name="ScatterSearch">/' "$IN" > "$D/input_seq.xml"
    IN="$D/input_seq.xml"
    echo "note: a sequential build -- $IN is the fixture under ScatterSearch"
    "$BIN" --dump-config "$IN" > "$D/dump1" 2> "$D/err1"
    rc=$?
fi
if [ "$rc" -ne 0 ]; then
    echo "FAIL: --dump-config $IN exited $rc (expected 0)"
    sed -n '1,15p' "$D/err1" | sed 's/^/      /'
    sed -n '1,15p' "$D/dump1" | sed 's/^/      /'
    exit 1
fi
echo "ok  : --dump-config runs without mpirun and exits 0"

# ---- 2. it printed the configuration --------------------------------------
check_line() {   # $1 = extended regex, $2 = what
    if grep -qE "$1" "$D/dump1"; then
        echo "ok  : $2"
    else
        echo "FAIL: $2 -- no line matching /$1/ in the dump"
        FAIL=1
    fi
}
check_line '(^|\.)typebench=noiseBBOB_suite$' "typebench reaches the dump"
check_line '(^|\.)dim=10$'                    "problem dimension reaches the dump"

# lb and ub are ten comma-separated values each. Counted, not merely present:
# the bounds loops in extract_element_problem are the place where a vector
# shorter or longer than <dim> used to go unnoticed.
count_values() {   # $1 = key suffix
    sed -n "s/^.*[.]$1=//p" "$D/dump1" | head -1 | awk -F, '{print NF}'
}
for k in lb ub; do
    n=$(count_values "$k")
    if [ "${n:-0}" -eq 10 ]; then
        echo "ok  : $k has 10 values"
    else
        echo "FAIL: $k has ${n:-0} values, expected 10"
        FAIL=1
    fi
done

# Every line is key=value, and the file is sorted by key. Both are contract:
# the diff in the parity tasks is a line diff, and an unsorted dump would show
# reordering as difference.
if grep -qvE '^[A-Za-z_][^=]*=' "$D/dump1"; then
    echo "FAIL: the dump has lines that are not key=value:"
    grep -nvE '^[A-Za-z_][^=]*=' "$D/dump1" | sed -n '1,5p' | sed 's/^/      /'
    FAIL=1
else
    echo "ok  : every line is key=value"
fi
if LC_ALL=C sort -c -t= -k1,1 "$D/dump1" 2>/dev/null; then
    echo "ok  : the dump is sorted by key"
else
    echo "FAIL: the dump is not sorted by key"
    FAIL=1
fi

# ---- 3. the dump is a function of the input -------------------------------
"$BIN" --dump-config "$IN" > "$D/dump2" 2>/dev/null
if cmp -s "$D/dump1" "$D/dump2"; then
    echo "ok  : two runs give a byte-identical dump"
else
    echo "FAIL: two runs of the same input gave different dumps:"
    diff "$D/dump1" "$D/dump2" | sed -n '1,10p' | sed 's/^/      /'
    FAIL=1
fi

# ---- 4. the parser's exit codes are inherited ------------------------------
# <typebench> is the first thing extract_element_test requires; without it the
# parser prints ERROR[17] and exits 17. The dump must not swallow that and
# report an empty configuration with rc=0.
cat > "$D/no_typebench.xml" <<'XMLEOF'
<xml>
    <run>
        <id> 1 </id>
        <log_scale> 0 </log_scale>
        <output> 0 </output>
        <verbose> 0 </verbose>
        <local_search> 0 </local_search>
        <stopping_criteria>
            <maxevaluation> 100 </maxevaluation>
            <vtr> -1e30 </vtr>
        </stopping_criteria>
    </run>
</xml>
XMLEOF
"$BIN" --dump-config "$D/no_typebench.xml" > "$D/dump3" 2> "$D/err3"
rc=$?
if [ "$rc" -eq 17 ]; then
    echo "ok  : a rejected input exits with the parser code (17), not 0"
else
    echo "FAIL: an input with no <typebench> exited $rc, expected 17"
    sed -n '1,10p' "$D/err3" | sed 's/^/      /'
    FAIL=1
fi

if [ "$FAIL" -eq 0 ]; then
    echo "PASS: --dump-config"
else
    echo "FAIL: --dump-config"
fi
exit $FAIL
