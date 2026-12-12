#!/bin/bash
#SBATCH -J jsonesc
#SBATCH -t 00:15:00
#SBATCH -n 3
#SBATCH --mem-per-cpu=6G
#SBATCH -p short
#SBATCH -o runs/jsonesc/%x_%A.out
#SBATCH -e runs/jsonesc/%x_%A.err
# runs/jsonesc/ must exist before sbatch: SLURM opens -o/-e before the
# script runs and cannot create the directory itself.
#
# The JSON front end builds an XML document by string concatenation, and the
# quote was not among the characters it escaped. The same helper writes the
# @name attribute of <method>, so a name carrying a quote closed the attribute
# and opened another one -- producing well-formed XML for a DIFFERENT
# configuration, which then ran without a word. That is the case worth having a
# test for: not a crash, a silent substitution.
#
# Control first. The JSON path has to keep working.
# Run from the repo root:  sbatch validation/job_json_escape.sh
set -u
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
source env_vars_export.sh
cd "$SLURM_SUBMIT_DIR"
D=runs/jsonesc
mkdir -p $D
FAIL=0

run() {   # name  input  expected_rc
    local name=$1 inp=$2 want=$3
    local out=$D/r_$name
    rm -rf ${out}*
    srun -n 3 bin/paralleltestbed_CORE "$inp" $out/ > $D/$name.log 2>&1
    local rc=$?
    if [ "$rc" = "$want" ]; then echo "ok   $name RC=$rc"
    else echo "FAIL $name RC=$rc want=$want"; FAIL=1; fi
}

echo "=============== CONTROL ==============="
run ctl_valid $D/base.json 0

echo
echo "=============== WHAT THE OLD EMITTER PRODUCED ==============="
# Not a rerun of the old binary: this is the exact XML the old sb_putc_esc
# emitted for  "@name": "saCeSS\" other=\"x"  -- &, < and > escaped, the quote
# passed through. It is well-formed, and that is the whole problem.
python3 - <<'PY'
import re
src = open('inputs/bbob_validate.xml').read()
src = re.sub(r'<method name="[^"]*"', '<method name="saCeSS" other="x"', src, count=1)
open('runs/jsonesc/oldform.xml', 'w').write(src)
PY
run old_form_runs_as_sacess $D/oldform.xml 0
echo "  ^ RC=0 means the injected attribute was accepted and the run went ahead"
echo "    as saCeSS. Nothing in the output says the configuration was not the"
echo "    one written down."

echo
echo "=============== NEGATIVES (current behaviour) ==============="
# The same name through the JSON front end. The quote is escaped now, so the
# name is the literal string saCeSS" other="x, which matches no method: the run
# is refused with ERROR[12] instead of quietly becoming saCeSS.
python3 - <<'PY'
import json
d = json.load(open('runs/jsonesc/base.json'))
d['method']['@name'] = 'saCeSS" other="x'
json.dump(d, open('runs/jsonesc/inject.json', 'w'), indent=1)
PY
run neg_attr_inject $D/inject.json 12

# A key that cannot be an XML element name. Before, this reached libxml2 as
# malformed markup and came back as "generated XML failed to parse", which names
# nothing; now the key is named.
python3 - <<'PY'
import json, collections
d = json.load(open('runs/jsonesc/base.json'), object_pairs_hook=collections.OrderedDict)
d['met hod'] = d.pop('method')
json.dump(d, open('runs/jsonesc/badkey.json', 'w'), indent=1)
PY
run neg_bad_key $D/badkey.json 1
if grep -q 'cannot be an XML element name' $D/neg_bad_key.log; then
    echo "ok   neg_bad_key names the offending key"
    grep -m1 "cannot be an XML element name" $D/neg_bad_key.log
else
    echo "FAIL neg_bad_key did not name the key"; FAIL=1
fi

echo
if [ "$FAIL" = 0 ]; then echo ">>> JSON ESCAPING: ALL GREEN"; else echo ">>> JSON ESCAPING: FAILURES"; fi
exit $FAIL
