#!/bin/bash
# JSON == XML, end to end: one run from an XML input and one from its JSON twin,
# same binary, same seed, must write the same results.h5.
#
#   cd <repo root>
#   sbatch -J <name> -n <ranks> -t 01:00:00 --mem-per-cpu=3G \
#          -o <out>.out -e <out>.err \
#          validation/job_json_xml_e2e.sh <case> <out> <binary> [<maxevaluation> [<xml> <json>]]
#   bash validation/job_json_xml_e2e.sh compare <out>     # the comparison alone, on a login node
#
# <case> is one of the four methods the 2026-09 campaigns ran:
#   ess     ScatterSearch, sequential binary, dhc
#   shade   shade, sequential binary, the roulette over <local_solvers> dhc, nl2sol.dn2gb
#   sacess  saCeSS, MPI binary at 2 ranks (master + 1 slave: nothing to race), dhc
#   coshade coshade, MPI binary at 2 ranks, the roulette over the same pair
# <xml> <json> is the template pair the two inputs are derived from: an XML input
# and its JSON twin, default inputs/AMIGO/TEMPLATE_B2_SACESS.{xml,json} (AMIGO B2,
# 116 parameters, every bound > 0, log scale), which is also the template the
# drivers derived every method from. The binary and the pair are arguments so
# that the same evidence can be taken again on other method code.
#
# The inputs are built the two ways campaigns build them: the XML by the sed
# lines of the drivers (run_arm.sh:102-111 for ess/shade, run_case.sh:82-89 for
# sacess/coshade, 2026-09-29) plus one line for the evaluation budget; the JSON by
# tools/derive_input.py from the twin, with the same settings by name. Their two
# --dump-config outputs must be identical before anything runs. Then three runs:
# xml_1 and xml_2 -- is this method bit-reproducible run to run at all? -- and
# json_1. An evaluation budget and an unreachable vtr end every run, so the
# trajectory is a function of the seed (validation/cmake_equivalence_run.sh says
# why).
#
# The comparison is validation/cmake_h5_compare.py: xml_1 vs xml_2 decides
# whether the case can say anything, xml_1 vs json_1 is the verdict. It needs
# h5py, i.e. the gate python, in a subshell of its own after the runs.
#
# Submitted from the repository root: SLURM runs a COPY of this script, so its
# own path says nothing about where the repository is; $SLURM_SUBMIT_DIR does.
set -u
ROOT=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/.." && pwd)}
cd "$ROOT" || exit 2
[ -f validation/cmake_h5_compare.py ] || { echo "FATAL: $ROOT is not the repository root"; exit 2; }
# The login-node dry run launches mpirun: Open MPI's session directory on
# node-local disk, not under a TMPDIR on Lustre. Inside a SLURM job the helper
# changes nothing (validation/ompi_session_dir.sh says why).
# shellcheck disable=SC1091
. "$ROOT/validation/ompi_session_dir.sh"

# `module` is an exported shell function here (Lmod); a batch shell that did not
# get it sources Lmod's initialisation, as validation/run_all_tests.sh does.
if ! type module >/dev/null 2>&1; then
    for _init in /usr/share/lmod/lmod/init/bash /etc/profile.d/modules.sh; do
        # shellcheck disable=SC1090
        [ -r "$_init" ] && . "$_init" && break
    done
fi
type module >/dev/null 2>&1 || { echo "FATAL: no 'module' command in this shell"; exit 2; }

compare() {   # $1 = out directory
    (
        module purge >/dev/null 2>&1
        module load cesga/2020 python/3.10.8 >/dev/null 2>&1
        # found rather than assumed: a run given an output directory that
        # already exists writes into <dir>/_1 (create_expetiment_struct's retry)
        h5() { find "$1/$2" -name results.h5 2>/dev/null | sort | head -1; }
        r() { python3 validation/cmake_h5_compare.py "$(h5 "$1" "$2")" "$(h5 "$1" "$3")" \
                  > "$1/cmp_$2_vs_$3.txt" 2>&1; }
        r "$1" xml_1 xml_2;  rr=$?
        r "$1" xml_1 json_1; rj=$?
        echo "xml_1 vs xml_2 : $(tail -1 "$1/cmp_xml_1_vs_xml_2.txt")"
        echo "xml_1 vs json_1: $(tail -1 "$1/cmp_xml_1_vs_json_1.txt")"
        grep -h "compared" "$1"/cmp_*.txt | sed 's/^/      /'
        if [ "$rr" -ne 0 ]; then
            sed 's/^/      /' "$1/cmp_xml_1_vs_xml_2.txt" | head -12
            # SUPPLEMENTARY, NOT THE VERDICT: the same three files compared with
            # the columns that a dataset's own `columns` attribute names as a
            # clock left out -- coshade's settings/rows "time", when each
            # configuration was adopted. cmake_h5_compare.py recognises clocks by
            # dataset name (and column 0 of a convergence table) and cannot know
            # this one, so two runs of one coshade input differ there and nowhere
            # else. Said here, labelled, so the reader sees whether that is all.
            python3 - "$(h5 "$1" xml_1)" "$(h5 "$1" xml_2)" "$(h5 "$1" json_1)" <<'PY'
import sys
import h5py
import numpy as np
sys.path.insert(0, "validation")
from cmake_h5_compare import walk, attrs_of, is_time


def masked(path):
    f = h5py.File(path, "r")
    out = {}
    for name, d in walk(f).items():
        if is_time(name):
            continue
        x = np.asarray(d[()])
        cols = d.parent.attrs.get("columns")
        if cols is not None and x.ndim == 2:
            names = (cols.decode() if isinstance(cols, bytes) else str(cols)).split(",")
            if len(names) == x.shape[1]:
                x = x[:, [i for i, n in enumerate(names) if not is_time(n)]]
        if name.lower().endswith("convergence") and x.ndim == 2 and x.shape[1] > 1:
            x = x[:, 1:]
        out[name] = x
    for k, v in attrs_of(f).items():
        if not is_time(k):
            out["@" + k] = np.asarray(v)
    return out


def differ(p, q):
    if set(p) != set(q):
        return ["the dataset/attribute sets differ"]
    return [k for k in sorted(p) if not (p[k].shape == q[k].shape and np.array_equal(p[k], q[k]))]


a, b, c = (masked(path) for path in sys.argv[1:4])
d1, d2 = differ(a, b), differ(a, c)
print("+++ supplementary (clock-named columns left out, %d datasets+attrs): xml_1 vs xml_2 %s, "
      "xml_1 vs json_1 %s" % (len(a), "identical" if not d1 else "DIFFER %s" % d1[:3],
                              "identical" if not d2 else "DIFFER %s" % d2[:3]))
PY
            echo ">>> E2E $1: NOT REPRODUCIBLE run to run (xml_1 vs xml_2): no verdict on XML vs JSON"
            exit 3
        fi
        if [ "$rj" -ne 0 ]; then
            sed 's/^/      /' "$1/cmp_xml_1_vs_json_1.txt" | head -20
            echo ">>> E2E $1: XML AND JSON DIFFER"
            exit 1
        fi
        echo ">>> E2E $1: XML == JSON (and bit-reproducible run to run, clocks excepted)"
    )
}

if [ "${1:-}" = compare ]; then
    [ $# -eq 2 ] || { echo "usage: $0 compare <out>"; exit 2; }
    compare "$2"
    exit $?
fi
[ $# -ge 3 ] || { echo "usage: $0 <ess|shade|sacess|coshade> <out> <binary> [<maxevaluation> [<xml> <json>]]"; exit 2; }
CASE=$1; OUT=$2; BIN=$3; MAXEVAL=${4:-2000}
TX=${5:-inputs/AMIGO/TEMPLATE_B2_SACESS.xml}
TJ=${6:-${TX%.xml}.json}
mkdir -p "$OUT" || exit 2
[ -f "$TX" ] && [ -f "$TJ" ] || { echo "FATAL: template pair $TX / $TJ not found"; exit 2; }

SEED=20261017; MAXT=1e10; LSON=1; SOLVER=dhc; PAIR=""
case $CASE in
    ess)     MNAME=ScatterSearch; STYLE=arm ;;
    shade)   MNAME=shade;         STYLE=arm;  SOLVER=""; PAIR="dhc, nl2sol.dn2gb" ;;
    sacess)  MNAME=saCeSS;        STYLE=case ;;
    coshade) MNAME=coshade;       STYLE=case; SOLVER=""; PAIR="dhc, nl2sol.dn2gb" ;;
    *) echo "FATAL: unknown case $CASE"; exit 2 ;;
esac

(
    export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
    module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl >/dev/null 2>&1
    set +u; . ./env_vars_export.sh >/dev/null 2>&1; set -u
    export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:${LD_LIBRARY_PATH:-}
    export OMP_NUM_THREADS=1
    unset HPCOPT_HDF5 HPCOPT_JSON LSBUDGET_GLOBAL
    echo "case=$CASE bin=$BIN md5=$(md5sum "$BIN" | cut -d' ' -f1) maxevaluation=$MAXEVAL"
    echo "templates=$TX / $TJ ranks=${SLURM_NTASKS:-?} host=$(hostname) start=$(date +%FT%T)"

    # ---- the XML, by the drivers' sed lines (verbatim) + the evaluation budget
    if [ "$STYLE" = arm ]; then SOLV="<solver>$SOLVER</solver>"; else SOLV="<solver> $SOLVER </solver>"; fi
    ARM=()
    [ "$STYLE" = arm ] && ARM=(-e "s#<n1>[^<]*</n1>#<n1> 10 </n1>#" -e "s#<balance>[^<]*</balance>#<balance> 0.5 </balance>#")
    sed -e "s#<output>[^<]*</output>#<output> 0 </output>#" \
        -e "s#<local_search>[^<]*</local_search>#<local_search> $LSON </local_search>#" \
        -e "s#<maxtime>[^<]*</maxtime>#<maxtime> $MAXT </maxtime>#" \
        -e "s#<vtr>[^<]*</vtr>#<vtr> -1e100 </vtr>#" \
        -e "s#<method name=\"[^\"]*\">#<method name=\"$MNAME\">#" \
        -e "s#<solver>[^<]*</solver>#$SOLV${PAIR:+<local_solvers> $PAIR </local_solvers>}#" \
        ${ARM[@]+"${ARM[@]}"} \
        -e "s#<verbose>#<seed> $SEED </seed>\n        <hdf5_output> 1 </hdf5_output>\n        <logfile> 0 </logfile>\n        <verbose>#" \
        -e "s#<maxevaluation>[^<]*</maxevaluation>#<maxevaluation> $MAXEVAL </maxevaluation>#" \
        "$TX" > "$OUT/input.xml"

    # ---- the JSON, by name
    SETS=(--set run.output=0 --set run.local_search=$LSON --set run.stopping_criteria.maxtime=$MAXT
          --set run.stopping_criteria.vtr=-1e100 --set method.@name=$MNAME
          --set "method.local_options.solver=$SOLVER" --set run.seed=$SEED
          --set run.hdf5_output=1 --set run.logfile=0
          --set run.stopping_criteria.maxevaluation=$MAXEVAL)
    [ -n "$PAIR" ] && SETS+=(--set "method.local_options.local_solvers=$PAIR")
    [ "$STYLE" = arm ] && SETS+=(--set method.local_options.n1=10 --set method.local_options.balance=0.5)
    python3 tools/derive_input.py "$TJ" "$OUT/input.json" "${SETS[@]}" || exit 1

    "$BIN" --dump-config "$OUT/input.xml"  > "$OUT/dump_xml.txt"  2>&1; rx=$?
    "$BIN" --dump-config "$OUT/input.json" > "$OUT/dump_json.txt" 2>&1; rj=$?
    if [ "$rx" -ne 0 ] || [ "$rj" -ne 0 ] || ! cmp -s "$OUT/dump_xml.txt" "$OUT/dump_json.txt"; then
        echo "FAIL: input.xml and input.json do not parse to the same configuration (rc $rx/$rj)"
        diff "$OUT/dump_xml.txt" "$OUT/dump_json.txt" | head -10
        exit 1
    fi
    echo "ok  : input.xml and input.json dump identically ($(wc -l < "$OUT/dump_xml.txt") lines)"

    for tag in xml_1 xml_2 json_1; do
        cfg=$OUT/input.xml; [ "$tag" = json_1 ] && cfg=$OUT/input.json
        # NOT created here: the binary creates its output directory, and given
        # one that exists it writes into <dir>/_1 instead
        rm -rf "${OUT:?}/$tag"
        T0=$(date +%s)
        if [ "$STYLE" = arm ]; then
            "$BIN" "$cfg" "$OUT/$tag" > "$OUT/$tag.stdout" 2> "$OUT/$tag.stderr"
        elif [ -n "${SLURM_JOB_ID:-}" ]; then
            srun -n "${SLURM_NTASKS:-2}" "$BIN" "$cfg" "$OUT/$tag" > "$OUT/$tag.stdout" 2> "$OUT/$tag.stderr"
        else
            mpirun --oversubscribe -np 2 "$BIN" "$cfg" "$OUT/$tag" > "$OUT/$tag.stdout" 2> "$OUT/$tag.stderr"
        fi
        rc=$?
        echo "run $tag: rc=$rc wall=$(( $(date +%s) - T0 ))s last: $(grep -a -E 'fbest|Best Known Solution fx' "$OUT/$tag.stdout" | tail -1)"
        [ "$rc" -eq 0 ] || { tail -15 "$OUT/$tag.stdout"; exit 1; }
    done
) || exit 1
compare "$OUT"
