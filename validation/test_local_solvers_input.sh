#!/bin/bash
# <local_solvers> grammar: exactly two whitelisted names, not together with a
# non-empty <solver>, and required by shade when <solver> is empty. Runs the
# sequential binary on a BBOB input that stops at once (maxtime 1) and reads
# the exit code and the ERROR / Local solver line.
set -u
cd "$(dirname "$0")/.." || exit 2
BIN=${HPCOPT_SEQ_BIN:-bin/paralleltestbed_CORE_gnu-seq_cmake}
[ -x "$BIN" ] || { echo "SKIP: $BIN not built"; exit 0; }
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
FAIL=0
mk() {  # $1 = <solver> text, $2 = <local_solvers> text or "-" for no element
    # the shipped input carries its own pair since 2026-09-30: drop it, the case writes its own
    sed -e "/<local_solvers>/d" -e "s#<solver>[^<]*</solver>#<solver>$1</solver>#" \
        -e "s#<method name=\"[^\"]*\">#<method name=\"shade\">#" \
        -e "s#<maxtime>[^<]*</maxtime>#<maxtime> 1 </maxtime>#" \
        inputs/coshade_bbob_validate.xml > "$T/in.xml"
    [ "$2" = "-" ] || sed -i "s#</solver>#</solver><local_solvers>$2</local_solvers>#" "$T/in.xml"
}
expect() {  # $1 = expected rc, $2 = label, $3 = text the stdout must contain ("" = none)
    rm -rf "$T/out"; mkdir -p "$T/out"
    "$BIN" "$T/in.xml" "$T/out/" > "$T/o.log" 2> "$T/e.log"; rc=$?
    if [ "$rc" -ne "$1" ] || { [ -n "$3" ] && ! grep -qF "$3" "$T/o.log"; }; then
        echo "FAIL: $2: rc=$rc (expected $1)"; grep -h "ERROR\|Local solver" "$T/o.log" "$T/e.log" | head -3; FAIL=1
    else echo "ok  : $2"; fi
}
mk "" "dhc, nlopt.SBPLX";         expect 0  "two names accepted" "Local solver: roulette over dhc / nlopt.SBPLX"
mk "" "dhc";                       expect 13 "one name refused" "ERROR[13]: <local_solvers>"
mk "" "dhc, nlopt.SBPLX, cmaes";   expect 13 "three names refused" "ERROR[13]: <local_solvers>"
mk "" "dhc, ipopt";                expect 13 "unknown name refused" "ERROR[13]: <local_solvers>"
mk "dhc" "dhc, nlopt.SBPLX";       expect 13 "list together with <solver> refused" "ERROR[13]: <local_solvers>"
mk "" "-";                         expect 13 "roulette without the list refused" "ERROR[13]: shade: <solver> is empty"
exit $FAIL
