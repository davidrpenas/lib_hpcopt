#!/bin/bash
# The SHARED input parser, driven from the XML side.
#
# input_module.c is the one field-mapping layer both formats reach: the .json
# front end has no parser of its own, it builds an XML document and hands it
# here. So a hole in this layer is a hole in both formats, and the cheapest way
# to aim at it is an .xml file -- no conversion in the way, and the JSON twin is
# covered by test_json_input.py (block 1r).
#
# Three properties, each of which was false before this task:
#
#   1. A <point> LONGER THAN ITS BUFFER IS REFUSED, not copied. The text of
#      every <point> was memmove'd into a 100000-byte block with no length in
#      the call at all, so a 120 kB point walked 20 kB past the end of a heap
#      allocation. What that produced was an rc of 139 or a glibc abort with no
#      field named -- and, on a quieter heap, a run that continued with the
#      allocator's bookkeeping overwritten.
#   2. <combination> IS 1 OR 2. Every eSS kernel branches on it with
#      `.eq. 1` / `.eq. 2` and has no else (scattersearchfunctions.f90:288,
#      scattersearch.f90:213, cess.f90:270, essm.f90:244, acessdist.f90:250),
#      and the merge that carries the input value in only tests `> 0`
#      (scattersearchfunctions.f90:~523). <combination> 7 therefore reached the
#      solver, matched neither branch, and the combination scheme was left as
#      whatever the arrays held.
#   3. AN ABSENT <regenerate> HAS A VALUE. It was the one <global_options>
#      field with no else branch, so with the usual input -- which does not
#      mention it -- the struct member kept whatever malloc had left there.
#      Asserted here from the XML side as well because it is the shared layer
#      that has to define it, not the JSON one.
#
# Everything runs through --dump-config, so no mpirun and no benchmark: what is
# under test is the parse, and the parse finishes before MPI_Init.
#
# Usage: bash validation/test_input_battery.sh   (needs the CORE binary and its
#                                                 runtime environment)
# Exit 0 iff every assertion passes.
set -uo pipefail
cd "$(dirname "$0")/.."     # repo root: the binary resolves
                            # ./lib/misqp/gnu/libmisqp.so relative to it
FAIL=0
# $HPCOPT_BIN overrides which binary is measured -- the CMake build's
# bin/paralleltestbed_CORE_cmake, a pinned bin/CORE_*. Default unchanged.
BIN=${HPCOPT_BIN:-./bin/paralleltestbed_CORE}

if [ ! -x "$BIN" ]; then
    echo "SKIP: $BIN not built"
    exit 0
fi

D=$(mktemp -d)
trap 'rm -rf "$D"' EXIT

"$BIN" --dump-config inputs/bbob_validate.xml > "$D/probe" 2>&1
PROBE_RC=$?
if [ $PROBE_RC -eq 127 ]; then
    echo "SKIP: rc=127, the binary could not be loaded (missing shared library)"
    exit 0
fi
# The method of the template. A SEQUENTIAL build refuses saCeSS (ERROR[32])
# before it prints anything -- the probe above is a saCeSS input -- so there the
# battery runs under ScatterSearch, which that build runs. The cases do not
# depend on the method; the one that does (a <parallelization> field, which a
# sequential build never reads) says so and is skipped there.
METHOD=saCeSS
[ $PROBE_RC -eq 32 ] && METHOD=ScatterSearch
echo "note: template method $METHOD"

# One template. $GLOBAL is the body of <global_options>, $POINTS the <point>
# elements, $METHOD the method name chosen above; none of them, and nothing else
# in the template, contains a dollar sign or a backquote of its own.
write_input() {   # $1 = path, $2 = global_options body, $3 = point elements
    GLOBAL=$2
    POINTS=$3
    cat > "$1" <<EOF
<xml>
    <run>
        <typebench> noiseBBOB_suite </typebench>
        <id> 101 </id>
        <log_scale> 1 </log_scale>
        <output> 1 </output>
        <verbose> 1 </verbose>
        <local_search> 1 </local_search>
        <stopping_criteria>
            <maxevaluation> 1000 </maxevaluation>
            <maxtime> 3 </maxtime>
            <vtr> -10e10 </vtr>
            <n_run> 1 </n_run>
        </stopping_criteria>
    </run>
    <method name="$METHOD">
        <user_options>
            <weight> default </weight>
        </user_options>
        <global_options>
$GLOBAL        </global_options>
        <local_options>
            <solver> dhc </solver>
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
        <migration_max_time> 10 </migration_max_time>
    </parallelization>
    <problem>
        <dim> 3 </dim>
        <ineq> 0 </ineq>
        <neq> 0 </neq>
        <int_var> 0 </int_var>
        <bin_var> 0 </bin_var>
        <lb>-5,-5,-5</lb>
        <ub>5,5,5</ub>
$POINTS    </problem>
</xml>
EOF
}

run_dump() {   # $1 = input path -> rc in $RC, output in $D/out
    "$BIN" --dump-config "$1" > "$D/out" 2>&1
    RC=$?
}

# ---- 1. a <point> far longer than the buffer it is copied into -------------
# 120 kB of "1," against a 100000-byte destination. The dimension is 3, so this
# point is wrong twice over -- but the LENGTH has to be what stops it, because
# the dimension check runs after the copy that used to overflow.
{
    printf '        <point>'
    awk 'BEGIN { for (i = 0; i < 60000; i++) printf "1,"; printf "1" }'
    printf '</point>\n'
} > "$D/bigpoint"
write_input "$D/big.xml" "" "$(cat "$D/bigpoint")"
run_dump "$D/big.xml"
if [ "$RC" -ge 128 ]; then
    echo "FAIL: a 120 kB <point> killed the process with rc=$RC (signal), not refused"
    sed -n '1,5p' "$D/out" | sed 's/^/      /'
    FAIL=1
elif [ "$RC" -ne 37 ]; then
    echo "FAIL: a 120 kB <point> exited $RC, expected 37"
    sed -n '1,5p' "$D/out" | sed 's/^/      /'
    FAIL=1
elif ! grep -q 'ERROR\[37\]' "$D/out" || ! grep -qi 'too long' "$D/out"; then
    echo "FAIL: a 120 kB <point> exits 37 but the message does not say it is too long"
    sed -n '1,5p' "$D/out" | sed 's/^/      /'
    FAIL=1
else
    echo "ok  : a 120 kB <point> is refused with ERROR[37] and rc=37, not a signal"
fi

# ---- 2. <combination> outside {1,2} -----------------------------------------
write_input "$D/comb7.xml" "            <combination> 7 </combination>
" ""
run_dump "$D/comb7.xml"
if [ "$RC" -eq 0 ]; then
    echo "FAIL: <combination> 7 was accepted (rc=0); no eSS kernel has a branch for it"
    FAIL=1
elif [ "$RC" -ge 128 ]; then
    echo "FAIL: <combination> 7 killed the process with rc=$RC"
    FAIL=1
elif ! grep -q 'combination' "$D/out"; then
    echo "FAIL: <combination> 7 exits $RC but the message does not name the field"
    sed -n '1,5p' "$D/out" | sed 's/^/      /'
    FAIL=1
else
    echo "ok  : <combination> 7 is refused with rc=$RC and the message names it"
fi

# The two values that ARE combination schemes still parse, and so does the
# "default" spelling every shipped input uses. A check that rejects everything
# would pass the case above and break every run.
for v in 1 2 default; do
    write_input "$D/comb$v.xml" "            <combination> $v </combination>
" ""
    run_dump "$D/comb$v.xml"
    if [ "$RC" -ne 0 ]; then
        echo "FAIL: <combination> $v was refused (rc=$RC)"
        sed -n '1,5p' "$D/out" | sed 's/^/      /'
        FAIL=1
    else
        echo "ok  : <combination> $v still parses"
    fi
done

# ---- 3. an absent <regenerate> still has a value ---------------------------
# -1 is the "the input did not say" sentinel of the whole <global_options>
# struct. What matters here is that the dump prints a DEFINED integer rather
# than whatever malloc left: an uninitialised read is not reliably reproducible,
# so this asserts the exact value, which is the only assertion that fails every
# time when the else branch goes missing again.
write_input "$D/noregen.xml" "            <dim_ref> default </dim_ref>
" ""
run_dump "$D/noregen.xml"
line=$(grep '^global_options.regenerate=' "$D/out")
if [ "$RC" -ne 0 ]; then
    echo "FAIL: the input without <regenerate> did not parse (rc=$RC)"
    sed -n '1,5p' "$D/out" | sed 's/^/      /'
    FAIL=1
elif [ "$line" != "global_options.regenerate=-1" ]; then
    echo "FAIL: expected global_options.regenerate=-1, got ${line:-<no such line>}"
    FAIL=1
else
    echo "ok  : an absent <regenerate> dumps -1, a defined value"
fi

# ---- 4. a missing block is refused with the code the program has for it ------
# ERROR[29] and ERROR[34] were unreachable. Each lives inside the function that
# reads its block, and load_configuration_from_doc calls that function only when
# the block exists: without <method> the loader returned 0 and the report was
# " Error in load configuration" with exit 1, naming nothing; without <problem>
# the input PARSED, with dim 0 and no bounds, and the run died later in
# whichever setup first read the bounds.
write_input "$D/base.xml" "" ""
for blk in method:29 problem:34; do
    name=${blk%%:*}; code=${blk##*:}
    sed "/<$name[ >]/,/<\/$name>/d" "$D/base.xml" > "$D/no_$name.xml"
    run_dump "$D/no_$name.xml"
    if [ "$RC" -ne "$code" ]; then
        echo "FAIL: an input with no <$name> exited $RC, expected $code"
        sed -n '1,4p' "$D/out" | sed 's/^/      /'
        FAIL=1
    elif ! grep -q "ERROR\[$code\]" "$D/out"; then
        echo "FAIL: an input with no <$name> exits $code without the ERROR[$code] message"
        FAIL=1
    else
        echo "ok  : an input with no <$name> is ERROR[$code]"
    fi
done

# ---- 5. an ERROR[44] names the element the input wrote ------------------------
# Two labels were the struct members': <id> was reported as <current_bench> and
# <migration_max_time> as <max_time_ite> -- names that appear in no input. A
# sequential build never reads <parallelization>, so the second case has
# nothing to say there.
for pair in "id:101" "migration_max_time:10"; do
    el=${pair%%:*}; val=${pair##*:}
    if [ "$el" = migration_max_time ] && [ "$METHOD" = ScatterSearch ]; then
        echo "skip: <$el> abc -- a sequential build does not read <parallelization>"
        continue
    fi
    sed "s#<$el> $val </$el>#<$el> abc </$el>#" "$D/base.xml" > "$D/bad_$el.xml"
    run_dump "$D/bad_$el.xml"
    if [ "$RC" -ne 44 ] || ! grep -q "<$el> is not a number" "$D/out"; then
        echo "FAIL: <$el> abc exited $RC and does not name <$el>:"
        grep 'ERROR' "$D/out" | head -2 | sed 's/^/      /'
        FAIL=1
    else
        echo "ok  : <$el> abc is ERROR[44] naming <$el>"
    fi
done

if [ "$FAIL" -eq 0 ]; then
    echo "PASS: shared input parser battery"
else
    echo "FAIL: shared input parser battery"
fi
exit $FAIL
