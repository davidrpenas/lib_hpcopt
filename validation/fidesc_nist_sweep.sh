#!/bin/bash
# fidesc_nist_sweep.sh SOLVER BIN MIN_REACHED_NATURAL MIN_REACHED_LOG
#
# Blocks 6h (fidesc) and 6i (fidesc.gn) of validation/run_all_tests.sh. One
# --localsolve-nist search per NIST problem (ids 1..27) and official start point
# (1 and 2), in natural coordinates (log_search 0) and in the log variant (1),
# with the settings fides-cpp's own NIST sweep was measured with: <evalmax> 5000,
# 60 s per search. 54 searches per space.
#
# Run from the repository root (the binary opens its libraries by cwd-relative
# paths), in the binary environment. For each space it checks:
#   - every search exits 0, prints its LSNIST line, and prints exactly one line
#     of the adapter, "fidesc gn=<0|1> exit=<code> (<name>) ...", with gn = 0 for
#     fidesc and 1 for fidesc.gn;
#   - <code> is one the adapter documents for a search that ran: 1, 2, 3 and
#     -1..-7. -100 (fidesc failed inside: LINALG, NOMEM, ...) is a FAIL here: no
#     NIST search needs it, and one that ends there is a defect to look at;
#   - at least MIN_REACHED_* of the 54 searches reach the certified SSR (the
#     LSNIST field reached=1). The floors in the blocks are the counts measured
#     when the blocks were written; fides-cpp's counts on the same sweep are
#     48/54 (fides) and 53/54 (fides.gn) in both spaces.
# Prints one FAIL line per bad search, one "miss" line per search that ended
# well but short of the certified SSR (name, start, LRE, exit), and one ok/FAIL
# summary line per space. Exit 0 iff no FAIL.
set -u
if [ $# -ne 4 ]; then
    echo "usage: fidesc_nist_sweep.sh fidesc|fidesc.gn <binary> <min reached natural> <min reached log>"
    exit 2
fi
SV=$1 BIN=$2 MINN=$3 MINL=$4
case "$SV" in
    fidesc)    GN=0 ;;
    fidesc.gn) GN=1 ;;
    *) echo "FAIL: fidesc_nist_sweep.sh: the solver is fidesc or fidesc.gn, not '$SV'"; exit 2 ;;
esac
export OPENBLAS_NUM_THREADS=1
FAIL=0
for LG in 0 1; do
    if [ "$LG" = 1 ]; then SPACE="log variant"; MIN=$MINL; else SPACE=natural; MIN=$MINN; fi
    total=0; valid=0; reached=0
    for id in $(seq 1 27); do
        for st in 1 2; do
            total=$((total + 1))
            out=$(timeout 120 "$BIN" --localsolve-nist "$SV" "$id" "$st" "$LG" 5000 60 2>&1); rc=$?
            line=$(printf '%s\n' "$out" | grep -a '^LSNIST' | tail -1)
            nfx=$(printf '%s\n' "$out" | grep -ac '^fidesc gn=')
            fx=$(printf '%s\n' "$out" | grep -a '^fidesc gn=' | tail -1)
            code=$(printf '%s\n' "$fx" | sed -n "s/^fidesc gn=$GN exit=\(-\{0,1\}[0-9][0-9]*\) (.*/\1/p")
            ename=$(printf '%s\n' "$fx" | sed -n 's/^fidesc gn=[01] exit=-\{0,1\}[0-9]* (\([^)]*\)).*/\1/p')
            case " 1 2 3 -1 -2 -3 -4 -5 -6 -7 " in
                *" ${code:-none} "*) okc=1 ;;
                *)                   okc=0 ;;
            esac
            if [ "$rc" -ne 0 ] || [ -z "$line" ] || [ "$nfx" -ne 1 ] || [ "$okc" = 0 ]; then
                echo "FAIL: $SV id $id start$st, $SPACE: rc $rc, $nfx adapter line(s): ${fx:-none}; ${line:-no LSNIST line}"
                printf '%s\n' "$out" | grep -av -e '^LSNIST' -e '^fidesc gn=' | tail -3 | sed 's/^/      /'
                FAIL=1
                continue
            fi
            valid=$((valid + 1))
            if printf '%s\n' "$line" | grep -q ' reached=1 '; then
                reached=$((reached + 1))
            else
                nm=$(printf '%s\n' "$line" | tr ' ' '\n' | sed -n 's/^name=//p')
                lre=$(printf '%s\n' "$line" | tr ' ' '\n' | sed -n 's/^lre=//p')
                echo "      miss: $nm start$st, $SPACE: LRE $lre, exit $code ($ename)"
            fi
        done
    done
    if [ "$valid" -eq "$total" ] && [ "$reached" -ge "$MIN" ]; then
        echo "ok  : $SV, $SPACE: $valid of $total searches ended with a documented code, $reached of $total reach the certified SSR (floor $MIN)"
    else
        echo "FAIL: $SV, $SPACE: $valid of $total searches ended with a documented code, $reached of $total reach the certified SSR (floor $MIN)"
        FAIL=1
    fi
done
exit $FAIL
