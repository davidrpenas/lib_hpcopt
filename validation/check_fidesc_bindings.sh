#!/bin/bash
#SBATCH -J fidescv5
#SBATCH -p short
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem-per-cpu=4G
#SBATCH -t 00:40:00
#
# fidesc's load, binding and threads checks, on the pinned binaries.
#   A. Symbols (nm, both binaries): no dynamic brentq; exactly one dynamic
#      fides_minimize, defined by an object under src/fidesc/ (fidesc's, not the
#      renamed fides-cpp wrapper's, which exports fidescpp_minimize); the twelve
#      BLAS/LAPACK routines of fidesc's linked backend are imported (undefined in
#      the binary) and the binary needs libopenblas.
#   B. Bindings (LD_DEBUG=bindings, the gnu-seq binary): ScatterSearch with
#      fidesc / fidesc.gn on AMIGO B2 (libAMIGObench.so, RTLD_GLOBAL), PEtab PLANG
#      3.1.0 (lib_cell_cycle_petab_bench.so, RTLD_GLOBAL | RTLD_DEEPBIND, MKL
#      inside) and VEP P1 (embedded CPython with numpy's own OpenBLAS), 30 s each,
#      lazy binding as in production; then --localsolve-nist fidesc and fidesc.gn
#      on misra1a with LD_BIND_NOW=1, which resolves every import at start-up.
#      Every binding the binary makes of one of the twelve routines must go to
#      the system OpenBLAS the binary is linked with (same realpath as the
#      libopenblas line of `ldd <seq binary>`; numpy's or MKL's own copies do not
#      count); the BIND_NOW runs must show all twelve; no other object may
#      bind a fides_*, fx_* or brentq symbol to the binary (CORE is linked
#      --export-dynamic, so a library importing them would get fidesc's).
#   C. Threads: no call_local_solver inside an OpenMP parallel region.
#      C1 static (the check that guards the OpenMP regions): every
#         !$OMP PARALLEL region of src/**/*.f90, with the closure
#         of the procedures it calls (CALL and function references, over every
#         SUBROUTINE/FUNCTION of src/), must not reach call_local_solver,
#         ssm_local_filters, hpcopt_localsolve_one, callfides, callfidesc or
#         callnl2sol; every #pragma omp parallel block of src/**/*.c may call
#         only omp_get_num_threads / omp_get_max_threads / omp_get_thread_num.
#      C2 smoke check of the shim, on the gnu-seq binary: ScatterSearch +
#         fidesc on NIST misra1a with OMP_NUM_THREADS=4, under an LD_PRELOAD
#         shim (validation/fidesc_ompcheck.c) that wraps three routines fidesc's
#         linked backend imports through the PLT (cblas_ddot, cblas_dgemv,
#         dnrm2_) and counts the calls made inside an OpenMP parallel region:
#         at least one call, none inside. The gnu-seq toolchain is built
#         WITHOUT -DOPENMP, so this binary has no OpenMP region of the
#         project compiled in and C2 cannot see a call inside one: it only
#         shows that the shim loads, intercepts fidesc's BLAS calls and reports.
#         C1 is what guards the OpenMP regions. Not gdb: ptrace is forbidden on
#         the login nodes (yama ptrace_scope 2) and on part of the compute nodes.
#
# Usage, from the root of the tree the binaries were built from (sbatch keeps
# the submit directory as the working directory):
#   sbatch -o <out>/v5_%j.out -e <out>/v5_%j.out validation/check_fidesc_bindings.sh <seq binary> <mpi binary> <out>
#   bash validation/check_fidesc_bindings.sh <seq binary> <mpi binary> <out>
# <out> must not exist. Exit 0 iff every check passes; one "ok  :" or "FAIL:" line each (a "WARN:" line informs and fails nothing).
set -u
if [ $# -ne 3 ]; then
    echo "usage: check_fidesc_bindings.sh <pinned gnu-seq binary> <pinned gnu-mpi binary> <out folder>"
    exit 2
fi
SEQ=$1 MPI=$2 OUT=$3
[ -f validation/run_all_tests.sh ] || { echo "FATAL: run from the tree root"; exit 2; }
TREE=$(pwd)
[ -e "$OUT" ] && { echo "FATAL: $OUT exists"; exit 2; }
for b in "$SEQ" "$MPI"; do [ -x "$b" ] || { echo "FATAL: $b is not executable"; exit 2; }; done
SEQ=$(cd "$(dirname "$SEQ")" && pwd)/$(basename "$SEQ")
MPI=$(cd "$(dirname "$MPI")" && pwd)/$(basename "$MPI")
mkdir -p "$OUT/cfg" || exit 2
OUT=$(cd "$OUT" && pwd)
FAIL=0
SYMS="cblas_ddot cblas_dgemv cblas_dsyrk cblas_daxpy cblas_dgemm dnrm2_ dsyevr_ dgesdd_ dgelsd_ dgelsy_ dgeev_ dsyevd_"

export PATH=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.0.5_ft3/bin:$PATH
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl >/dev/null 2>&1
set +u
# shellcheck disable=SC1091
. ./env_vars_export.sh >/dev/null 2>&1
set -u
export LD_LIBRARY_PATH=/opt/cesga/2020/software/Core/python/3.9.9/lib:${LD_LIBRARY_PATH:-}
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} date=$(date -Is) tree=$TREE ($(git rev-parse --short HEAD))"
echo "seq=$SEQ md5=$(md5sum < "$SEQ" | cut -c1-32)"
echo "mpi=$MPI md5=$(md5sum < "$MPI" | cut -c1-32)"

# ---- A. symbols ------------------------------------------------------------
for B in "$SEQ" "$MPI"; do
    bn=$(basename "$B")
    ndef() { nm -D --defined-only "$B" | awk -v s="$1" '$3 == s' | wc -l; }
    nb=$(ndef brentq); nf=$(ndef fides_minimize); nc=$(ndef fidescpp_minimize)
    if [ "$nb" -eq 0 ] && [ "$nf" -eq 1 ] && [ "$nc" -eq 1 ]; then
        echo "ok  : A. $bn exports no brentq, one fides_minimize and one fidescpp_minimize"
    else
        echo "FAIL: A. $bn exports brentq x$nb, fides_minimize x$nf, fidescpp_minimize x$nc (expected 0, 1, 1)"; FAIL=1
    fi
    miss=""
    for s in $SYMS; do
        nm -D --undefined-only "$B" | awk '{ print $NF }' | sed 's/@.*//' | grep -qx "$s" || miss="$miss $s"
    done
    ob=$(ldd "$B" | awk '/libopenblas/ { print $3 }')
    if [ -z "$miss" ] && [ -n "$ob" ]; then
        echo "ok  : A. $bn imports the twelve routines and needs $ob -> $(readlink -f "$ob")"
    else
        echo "FAIL: A. $bn: not imported:${miss:- none}; libopenblas: ${ob:-not needed}"; FAIL=1
    fi
done
defs=$(nm -A --defined-only src/fidesc/*.o src/method_module/fides_wrap.o 2>/dev/null | grep -E ' T fides_minimize$' | cut -d: -f1)
if [ "$(printf '%s\n' "$defs" | grep -c .)" -eq 1 ] && printf '%s\n' "$defs" | grep -q '^src/fidesc/'; then
    echo "ok  : A. the one object that defines fides_minimize is $defs"
else
    echo "FAIL: A. objects defining fides_minimize: ${defs:-none} (expected exactly one, under src/fidesc/)"; FAIL=1
fi

# ---- B. bindings -------------------------------------------------------------
JOB=validation/job_fidesc_compare.sh
bash $JOB mkcase inputs/AMIGO/TEMPLATE_B2_SACESS.xml "$OUT/cfg/b2_fidesc.xml" fidesc 30 20260901 0 1160 || FAIL=1
CASES="b2_fidesc pl310_fidesc_gn vep1_fidesc_gn"
if [ -f inputs/PEtab_PL_v3_1_0_SACESS.xml ]; then
    bash $JOB mkcase inputs/PEtab_PL_v3_1_0_SACESS.xml "$OUT/cfg/pl310_fidesc_gn.xml" fidesc.gn 30 20260901 0 1580 || FAIL=1
elif [ "${HPCOPT_SUITE_REQUIRE_ALL:-0}" = 1 ]; then
    echo "FAIL: PLANG problems not in this tree (inputs/PEtab_PL_v3_1_0_SACESS.xml is missing), and HPCOPT_SUITE_REQUIRE_ALL=1"
    FAIL=1
    CASES="b2_fidesc vep1_fidesc_gn"
else
    # the public snapshot of this repository has no PLANG run configurations
    echo "SKIP: PLANG problems not in this tree (inputs/PEtab_PL_v3_1_0_SACESS.xml is missing)"
    [ -n "${HPCOPT_SUITE_SKIPS:-}" ] && echo "part PLANG problems" >> "$HPCOPT_SUITE_SKIPS"
    CASES="b2_fidesc vep1_fidesc_gn"
fi
bash $JOB mkcase inputs/Python_P1.xml "$OUT/cfg/vep1_fidesc_gn.xml" fidesc.gn 30 20260901 0 850 || FAIL=1
for c in $CASES; do
    mkdir -p "$OUT/run_$c"
    LD_DEBUG=bindings LD_DEBUG_OUTPUT="$OUT/ld_$c" timeout 600 "$SEQ" "$OUT/cfg/$c.xml" "$OUT/run_$c/" \
        > "$OUT/$c.stdout" 2> "$OUT/$c.stderr"
    rcc=$?
    echo "run $c: rc=$rcc fidesc lines=$(grep -c '^fidesc gn=' "$OUT/$c.stdout")"
    # A lazy-binding case whose searches were all refused by the budget saw only
    # fidesc's setup routines bind, not the iteration path (seen on B2 and
    # PLANG 3.1.0: local_evals=0). Said, not failed: the iteration path is covered by VEP1 and
    # by the LD_BIND_NOW runs below.
    nsearch=$(grep -cE '^fidesc gn=[01] .* local_evals=[1-9]' "$OUT/$c.stdout")
    if [ "$rcc" -ne 0 ] || [ "$nsearch" -eq 0 ]; then
        echo "WARN: run $c: rc=$rcc, fidesc lines with local_evals>0: $nsearch; its bindings show fidesc's setup, not necessarily a search"
    fi
done
for s in fidesc fidesc.gn; do
    t=$(printf '%s' "$s" | tr . _)
    LD_BIND_NOW=1 LD_DEBUG=bindings LD_DEBUG_OUTPUT="$OUT/ld_now_$t" timeout 120 "$SEQ" --localsolve-nist "$s" 18 1 \
        > "$OUT/now_$t.stdout" 2>&1
    echo "run now_$t: rc=$? $(grep -a '^LSNIST' "$OUT/now_$t.stdout" | grep -o 'reached=[01]')"
done
# The one OpenBLAS every binding must reach: the one the seq binary is linked with.
OBLAS=$(ldd "$SEQ" | awk '/libopenblas/ { print $3; exit }')
if [ -n "$OBLAS" ] && [ -e "$OBLAS" ]; then
    OBLAS_REAL=$(readlink -f "$OBLAS")
    echo "B. expected OpenBLAS (ldd $(basename "$SEQ")): $OBLAS -> $OBLAS_REAL"
else
    echo "FAIL: B. ldd $(basename "$SEQ") has no libopenblas line (or it does not resolve): ${OBLAS:-none}"; FAIL=1
    OBLAS_REAL=NO_LIBOPENBLAS_IN_LDD
fi
# The cases whose LD_DEBUG output is checked: the lazy runs that ran ($CASES)
# and the two BIND_NOW runs.
CHECKED="$CASES now_fidesc now_fidesc_gn" python3 - "$SEQ" "$OUT" "$OBLAS_REAL" $SYMS <<'PY' || FAIL=1
import glob, os, re, sys
binary, out, oblas, syms = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
LINE = re.compile(r"binding file (\S*) \[\d+\] to (\S*) \[\d+\]: normal symbol `([^']*)'")
base = os.path.basename(binary)
def is_core(f):
    # LD_DEBUG names the main program by the path it was started with (empty on some glibc versions)
    return f == "" or os.path.basename(f) == base
fail = 0
for case in os.environ["CHECKED"].split():
    files = glob.glob(os.path.join(out, "ld_%s.*" % case))
    if not files:
        print("FAIL: B. %s: no LD_DEBUG output" % case); fail = 1; continue
    seen, wrong, leaks = {}, [], []
    for fn in files:
        for line in open(fn, errors="replace"):
            m = LINE.search(line)
            if not m:
                continue
            src, dst, sym = m.groups()
            if is_core(src) and sym in syms:
                seen.setdefault(sym, set()).add(dst)
                if os.path.realpath(dst) != oblas:
                    wrong.append("%s -> %s (%s)" % (sym, dst, os.path.realpath(dst)))
            if not is_core(src) and is_core(dst) and (sym.startswith(("fides_", "fx_")) or sym == "brentq"):
                leaks.append("%s imports %s from the binary" % (src, sym))
    need_all = case.startswith("now_")
    missing = [s for s in syms if s not in seen]
    tgt = sorted({d for v in seen.values() for d in v})
    if wrong or leaks or (need_all and missing) or not seen:
        print("FAIL: B. %s: %d of 12 routines bound%s%s%s" % (
            case, len(seen), "; to the wrong object: " + ", ".join(wrong) if wrong else "",
            "; leaks: " + ", ".join(leaks) if leaks else "",
            "; never bound: " + " ".join(missing) if need_all and missing else ""))
        fail = 1
    else:
        print("ok  : B. %s: %d of 12 routines bound, all to %s = %s (%s); no library imports fides_/fx_/brentq from the binary"
              % (case, len(seen), ", ".join(tgt), oblas, " ".join(sorted(seen))))
sys.exit(fail)
PY

# ---- C1. OpenMP regions, static -------------------------------------------------
python3 - "$TREE" <<'PY' || FAIL=1
import os, re, sys
root = sys.argv[1]
FORBID = {"call_local_solver", "ssm_local_filters", "hpcopt_localsolve_one", "callfides", "callfidesc", "callnl2sol"}
PROC = re.compile(r"^\s*(?!end\b)(?:[\w\s(),=*]*\s)?(subroutine|function)\s+([a-z_]\w*)", re.I)
ENDP = re.compile(r"^\s*end\s*(subroutine|function)\b", re.I)
CALL = re.compile(r"\bcall\s+([a-z_]\w*)", re.I)
REF = re.compile(r"\b([a-z_]\w*)\s*\(", re.I)
DO = re.compile(r"^\s*(?:\w+\s*:\s*)?do\b", re.I)
ENDDO = re.compile(r"^\s*end\s*do\b|^\s*enddo\b", re.I)
OMP_PAR = re.compile(r"^\s*!\$omp\s+parallel\b", re.I)
OMP_END_PAR = re.compile(r"^\s*!\$omp\s+end\s+parallel\b", re.I)

def code(line):
    return line.split("!", 1)[0]

files = []
for d, _, fs in os.walk(os.path.join(root, "src")):
    files += [os.path.join(d, f) for f in fs if f.lower().endswith(".f90")]
bodies, regions = {}, []
for fn in sorted(files):
    lines = open(fn, errors="replace").read().splitlines()
    stack = []
    for ln in lines:
        c = code(ln)
        m = PROC.match(c)
        if m and not c.strip().lower().startswith(("call ", "end")):
            stack.append(m.group(2).lower())
            bodies.setdefault(stack[-1], [])
            continue
        if ENDP.match(c) and stack:
            stack.pop()
            continue
        for p in stack:
            bodies[p].append(c)
    i = 0
    while i < len(lines):
        if OMP_PAR.match(lines[i]):
            start, kind = i, ("do" if re.search(r"parallel\s+do", lines[i], re.I) else "par")
            j = i + 1
            while j < len(lines) and (lines[j - 1].rstrip().endswith("&") or re.match(r"^\s*!\$omp&", lines[j], re.I)):
                j += 1
            body, depth, seen_do = [], 0, False
            while j < len(lines):
                if OMP_END_PAR.match(lines[j]):
                    break
                c = code(lines[j])
                if kind == "do":
                    if DO.match(c):
                        depth += 1; seen_do = True
                    elif ENDDO.match(c):
                        depth -= 1
                body.append(c)
                if kind == "do" and seen_do and depth == 0:
                    break
                j += 1
            regions.append((os.path.relpath(fn, root), start + 1, kind, body))
            i = j
        i += 1
known = set(bodies)
def callees(text_lines):
    out = set()
    for c in text_lines:
        out |= {n.lower() for n in CALL.findall(c)}
        out |= {n.lower() for n in REF.findall(c) if n.lower() in known}
    return out
fail = 0
for fn, line, kind, body in regions:
    direct = callees(body)
    todo, closure = list(direct), set(direct)
    while todo:
        p = todo.pop()
        for q in callees(bodies.get(p, [])):
            if q not in closure:
                closure.add(q); todo.append(q)
    bad = sorted(closure & FORBID)
    if bad:
        print("FAIL: C1. %s:%d (%s region) reaches %s" % (fn, line, kind, ", ".join(bad))); fail = 1
    else:
        print("ok  : C1. %s:%d (%s region): calls %s; %d procedures reachable, no local solver"
              % (fn, line, kind, ", ".join(sorted(direct)) or "nothing", len(closure)))
ALLOWED = {"omp_get_num_threads", "omp_get_max_threads", "omp_get_thread_num"}
for d, _, fs in os.walk(os.path.join(root, "src")):
    for f in sorted(fs):
        if not f.endswith(".c"):
            continue
        p = os.path.join(d, f)
        txt = open(p, errors="replace").read().splitlines()
        for k, ln in enumerate(txt):
            if not re.match(r"^\s*#\s*pragma\s+omp\s+parallel\b", ln):
                continue
            blk, depth, started = [], 0, False
            for ln2 in txt[k + 1:]:
                blk.append(ln2)
                depth += ln2.count("{") - ln2.count("}")
                started = started or "{" in ln2
                if started and depth <= 0:
                    break
            calls = {n for n in REF.findall("\n".join(blk))} - {"if", "for", "while", "switch", "sizeof", "return"}
            extra = sorted(calls - ALLOWED)
            rel = os.path.relpath(p, root)
            if extra:
                print("FAIL: C1. %s:%d: #pragma omp parallel block calls %s" % (rel, k + 1, ", ".join(extra))); fail = 1
            else:
                print("ok  : C1. %s:%d: #pragma omp parallel block calls only %s" % (rel, k + 1, ", ".join(sorted(calls)) or "nothing"))
if not regions:
    print("FAIL: C1. no !$OMP PARALLEL region found: the scan is broken"); fail = 1
sys.exit(fail)
PY

# ---- C2. smoke check of the OpenMP shim on the seq binary -----------------------
# The gnu-seq binary is built without -DOPENMP: no OpenMP region of the project is
# compiled into it, so in_parallel=0 here is not evidence about those regions (C1
# is). C2 shows the shim loads, sees fidesc's BLAS calls and reports them.
NIST18=$(ls inputs/nist/nist_18_*.xml | head -1)
sed -e 's#<method name="[^"]*">#<method name="ScatterSearch">#' \
    -e 's#<solver>[^<]*</solver>#<solver> fidesc </solver>#' \
    -e 's#<maxtime>[^<]*</maxtime>#<maxtime> 20 </maxtime>#' "$NIST18" > "$OUT/cfg/nist18_fidesc_ss.xml"
grep -q '<solver> fidesc </solver>' "$OUT/cfg/nist18_fidesc_ss.xml" || { echo "FAIL: C2. could not derive the input"; FAIL=1; }
if gcc -O1 -Wall -shared -fPIC -fopenmp -o "$OUT/libompcheck.so" validation/fidesc_ompcheck.c -ldl > "$OUT/ompcheck_build.log" 2>&1; then
    mkdir -p "$OUT/run_omp"
    OMP_NUM_THREADS=4 LD_PRELOAD="$OUT/libompcheck.so" timeout 600 "$SEQ" "$OUT/cfg/nist18_fidesc_ss.xml" "$OUT/run_omp/" \
        > "$OUT/omp.stdout" 2> "$OUT/omp.stderr"
    orc=$?
    nls=$(grep -c '^fidesc gn=' "$OUT/omp.stdout")
    ol=$(grep '^OMPCHECK' "$OUT/omp.stderr" | tail -1)
    calls=$(printf '%s\n' "$ol" | sed -n 's/.*calls=\([0-9]*\).*/\1/p')
    inpar=$(printf '%s\n' "$ol" | sed -n 's/.*in_parallel=\([0-9]*\).*/\1/p')
    if [ "$orc" -eq 0 ] && [ "$nls" -ge 1 ] && [ "${calls:-0}" -ge 1 ] && [ "${inpar:-1}" -eq 0 ]; then
        echo "ok  : C2. shim smoke check on the seq binary (no OpenMP regions compiled in; C1 guards them): $nls fidesc searches under OMP_NUM_THREADS=4, $calls BLAS calls of fidesc's intercepted, in_parallel=0 ($ol)"
    else
        echo "FAIL: C2. shim smoke check on the seq binary: rc $orc, $nls fidesc searches, shim: ${ol:-no OMPCHECK line} (at least one intercepted call and in_parallel=0 expected)"
        tail -3 "$OUT/omp.stderr" | sed 's/^/      /'; FAIL=1
    fi
else
    echo "FAIL: C2. shim smoke check: validation/fidesc_ompcheck.c did not build:"; head -5 "$OUT/ompcheck_build.log" | sed 's/^/      /'; FAIL=1
fi

echo
if [ "$FAIL" -eq 0 ]; then echo ">>> fidesc bindings: ALL GREEN"; else echo ">>> fidesc bindings: FAILURES (see above)"; fi
exit $FAIL
