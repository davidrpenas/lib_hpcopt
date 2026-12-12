#!/bin/bash
# A current run of a 2024 configuration against the 2024 run it repeats: each
# held to the manifest rules of its own output layer (the current one to head's,
# with its stdout; the 2024 one to v2023's or v2024's, sampled), then their file
# names compared, and the header of every CSV they share.
#   compare_with_2024.sh <current run dir> <its stdout> <2024 run dir> <v2023|v2024> <method> <nproc> [<maxtime>]
# Gate environment (python/3.10.8). The switches are the ones of the 2024
# inputs: detail files on, no merged files, logfiles on, <verbose> 1. File names
# differ exactly where docs/output_formats.md section 9 says (D01, D05, D07);
# every shared CSV header must be identical. Exit 1 on any other difference.
set -u
CUR=${1:?current run dir}; OUT=${2:?its stdout}; OLD=${3:?2024 run dir}; VER=${4:?v2023 or v2024}
M=${5:?method}; NP=${6:?nproc}; MT=${7:-}
HERE=$(cd "$(dirname "$0")/.." && pwd)
FAIL=0
python3 "$HERE/check_output_manifest.py" "$CUR" --version head --method "$M" --nproc "$NP" \
    --detail 1 --hdf5 0 --json 0 --logfile 1 --verbose 1 ${MT:+--maxtime "$MT"} --stdout "$OUT" || FAIL=1
python3 "$HERE/check_output_manifest.py" "$OLD" --version "$VER" --method "$M" --nproc "$NP" \
    --detail 1 --verbose 1 --sample 2000 || FAIL=1
echo "== file names (< 2024, > now)"
diff <(ls "$OLD") <(ls "$CUR")
echo "== CSV headers"
for f in $(cd "$OLD" && ls -- *.csv); do
    [ -f "$CUR/$f" ] || continue
    a=$(head -1 "$OLD/$f"); b=$(head -1 "$CUR/$f")
    if [ "$a" = "$b" ]; then echo "same   $f: '$a'"; else echo "DIFFER $f: '$a' vs '$b'"; FAIL=1; fi
done
exit $FAIL
