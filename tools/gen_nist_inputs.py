#!/usr/bin/env python3
"""Write every shipped NIST StRD input: 27 single problems and the 27-problem
sweep, each in both formats.

    python3 tools/gen_nist_inputs.py            # write the 56 files
    python3 tools/gen_nist_inputs.py --check    # build them in memory and
                                                # compare with what is on disk

The whole directory comes from here and from nowhere else, which is the rule
gen_campaign_json.py already records for inputs/campaign_json: a file that is
generated and then hand-edited leaves no way to tell an intended edit from a
stale one. The check is the one the phase-4 generators are held to,

    python3 tools/gen_nist_inputs.py
    git diff --exit-code inputs/nist inputs/nist_suite.xml inputs/nist_suite.json

and `--check` is the same statement made without writing into the tree, which is
what lets the login-node suite run it while others use the same tree.

WHERE THE NUMBERS COME FROM. Nothing about a certified problem is typed into
this file. `dim`, `lb` and `ub` are read at generation time from bin/nist_info,
which is `make nist-info` over the same extern "C" seam (benchmarks/nist/include/
nist/nist_capi.h) that the library itself calls at run time. If the helper is
missing the generator stops and says how to build it; it does not fall back to a
remembered table, because a remembered table is exactly the thing that can drift
away from the port while every test stays green.

WHY THE <problem> BLOCK IS THERE AT ALL, GIVEN THAT IT IS OVERRIDDEN.
setup_nist_benchmark replaces dim, both bound arrays, both start points and the
VTR from the C API -- so the block below is dead weight at run time. It is not
optional at PARSE time: extract_element_problem counts the lb/ub entries against
<dim> and exits ERROR[37] when they disagree, and that happens before any setup
runs. Writing the real box is therefore not a decoration but the cheapest way to
keep the file both valid and honest: the placeholder says what the problem
actually is, so a reader who diffs the file against the port finds them equal.

WHAT IS DELIBERATELY NOT EMITTED.

  * <point>. setup_nist_benchmark pushes NIST start 1 and start 2 itself, with
    F0 = DBL_MAX ("value not known"), and frees whatever the parser left there.
    A <point> here would be parsed, allocated, and thrown away -- and would then
    disagree with the file the moment the port's start points were corrected.
    bin/nist_info prints b0 all the same, so a later task that wants an explicit
    point has the number from the same source.
  * A tight <vtr>. The real target is derived per problem from the certified sum
    of squares (relative 1e-9, absolute 1e-18 for lanczos1-3); the user's value
    is kept only when it is TIGHTER. VTR_LOOSE below is far above every
    certified SSR (the largest is rat43's 8786), so the derived target wins at
    every id and the number in the file cannot silently become the stopping
    rule.
  * <log_scale> 1. Both values load. typebench nist refused 1 with ERROR[46]
    until 3f86d2d (2026-10-23), from when the log scale translated the whole
    problem and so moved the certified point; since the natural-coordinates work
    it only decides where new points are drawn -- the sampling space, log(x +
    shift) per variable, with a shift where a box reaches zero (hahn1's fourth
    upper bound IS zero) or crosses it -- and the box, the start points, the
    certified point and the cost stay natural. 0, the linear draw over the
    natural box, is the shipped default because it is the plain one; a run that
    wants the log draw sets 1 (and <log_search> 1 to search there too).
  * <output>. It is the legacy spelling of <detail_output> and the parser lets
    detail_output win when both appear. One of the two is required (ERROR[21]);
    writing both would mean writing a field that does nothing.

THE JSON TWIN IS NOT WRITTEN BY THIS FILE. It is gen_json_inputs.build() over
the XML this file just produced -- the same converter validation/
test_input_parity.py uses to check every shipped input, and the same one
inputs/json was generated with. Two generators for two formats would be two
chances to disagree about what "the same input" means; here the XML is the
source and the JSON is a function of it.
"""
import io
import os
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import gen_json_inputs as gen                                  # noqa: E402

NIST_INFO = os.path.join(ROOT, "bin", "nist_info")
OUT_DIR = os.path.join(ROOT, "inputs", "nist")
SUITE_XML = os.path.join(ROOT, "inputs", "nist_suite.xml")
SUITE_JSON = os.path.join(ROOT, "inputs", "nist_suite.json")

# ---------------------------------------------------------------------------
# the settings every generated input shares
# ---------------------------------------------------------------------------

# One seed for the whole family, so that two problems of one sweep differ by the
# problem and not by the stream. <seed> is read WITHOUT the "default" test and a
# negative value is ERROR[44]; 0 would mean clock+pid, i.e. not reproducible.
SEED = 20260914

# The budget. This is a benchmark setting and not a smoke: 20000 evaluations is
# roughly ten times what the 27 problems needed to reach their certified value
# in the 7.4 sweep, so a problem that does not converge here has not run out of
# room. inputs/nist_suite.xml carried 2000/30 while it was hand-written for a
# smoke; regenerating it replaces those with the family's own budget.
MAXEVALUATION = 20000
MAXTIME = 60

# Loose ON PURPOSE -- see the header. Written as the lexeme, not as a float, so
# that the file says "ten to the ten" rather than eleven digits.
VTR_LOOSE = "1e10"

# nl2sol.dn2gb is the Gauss-Newton local solver: it is the one that consumes the
# residuals and the Jacobian typebench nist exposes, which is what makes this
# family worth having. ls_gn_convention("nist") is GN_SSQ, so the 2 in
# g = 2*J^T*R and the 2 in the Gauss-Newton Hessian agree.
LOCAL_SOLVER = "nl2sol.dn2gb"

N_RUN = 1

# The id whose box stands in the <problem> block of the SUITE input. Any of the
# 27 would parse; 1 is the first problem the sweep sets up, so the placeholder
# is also the only configuration the file is ever momentarily right about.
SUITE_PLACEHOLDER_ID = 1


# ---------------------------------------------------------------------------
# bin/nist_info
# ---------------------------------------------------------------------------

class Problem(object):
    """One certified problem, exactly as the C seam reports it."""

    def __init__(self, fields):
        self.id = int(fields[0])
        self.name = fields[1]
        self.n = int(fields[2])
        self.m = int(fields[3])
        rest = fields[4:]
        want = 3 * self.n + 1
        if len(rest) != want:
            raise ValueError("id %d: nist_info printed %d numbers, expected %d"
                             % (self.id, len(rest), want))
        self.lb = [float(t) for t in rest[0:self.n]]
        self.ub = [float(t) for t in rest[self.n:2 * self.n]]
        self.b0 = [float(t) for t in rest[2 * self.n:3 * self.n]]
        self.fbst = float(rest[-1])


def read_problems():
    """The 27 problems, from the helper. Absent helper -> a loud failure."""
    if not os.access(NIST_INFO, os.X_OK):
        raise SystemExit(
            "gen_nist_inputs: %s is missing.\n"
            "  It is the build-time oracle for <dim>/<lb>/<ub> and there is no\n"
            "  fallback for it here on purpose. Build it with:\n"
            "      module load cesga/2020 gcc openmpi/4.0.5_ft3\n"
            "      make nist-info" % NIST_INFO)
    out = subprocess.check_output([NIST_INFO], cwd=ROOT).decode("ascii")
    problems = [Problem(line.split()) for line in out.splitlines() if line.strip()]
    if not problems or [p.id for p in problems] != list(range(1, len(problems) + 1)):
        raise SystemExit("gen_nist_inputs: %s did not print ids 1..N in order"
                         % NIST_INFO)
    return problems


# ---------------------------------------------------------------------------
# one double, as the input file writes it
# ---------------------------------------------------------------------------

def num(v):
    """The shortest text that names this double exactly.

    repr() of a Python float is the shortest string that reads back as the same
    binary64, so nothing is lost between bin/nist_info's %.17g and the file; and
    a whole value is written without its ".0" because that is what
    json_input.c's sb_put_num does with the same number, which keeps the two
    routes writing one lexeme instead of two.
    """
    if v != v or v in (float("inf"), float("-inf")):
        raise ValueError("a bound is not finite: %r" % (v,))
    if v == int(v) and -1e15 < v < 1e15:
        return "%d" % int(v)
    return repr(v)


def vec(values):
    return ",".join(num(v) for v in values)


# ---------------------------------------------------------------------------
# the XML
# ---------------------------------------------------------------------------

SINGLE_HEADER = """\
    <!-- NIST StRD PROBLEM %(id)d: %(name)s, %(n)d parameters, %(m)d observations.

         GENERATED by tools/gen_nist_inputs.py. Edit the generator, not this
         file: `python3 tools/gen_nist_inputs.py` has to leave inputs/nist
         unchanged, and the login-node suite checks that it does.

         <typebench> nist </typebench> with <id> %(id)d </id> selects this problem;
         ids outside 1..27 are ERROR[50]. setup_nist_benchmark then OVERRIDES
         dim, lb, ub, both start points and the VTR from the C seam, so the
         <problem> block below is what the XML validator needs during the parse
         (it counts lb/ub against dim) and not what the run uses. The values are
         the certified ones all the same, read from bin/nist_info.

         Certified sum of squares: %(fbst)s
         The Value To Reach is derived from it per problem (relative 1e-9, or
         absolute 1e-18 for lanczos1-3); the <vtr> below is deliberately far
         above it so that the derived target is the one that wins.

         <log_scale> 0 draws new points linearly over the natural box; 1 draws
         them in the log box, log(x + shift) per variable with a shift where the
         box reaches or crosses zero, and <log_search> 1 searches there too. Both
         are accepted since 2026-10-23 (it was ERROR[46]): the box, the start
         points, the certified point and the cost stay natural either way. -->
"""

SUITE_HEADER = """\
    <!-- THE 27 NIST StRD NONLINEAR-REGRESSION PROBLEMS, AS ONE SWEEP.

         GENERATED by tools/gen_nist_inputs.py, like inputs/nist/*. Edit the
         generator, not this file.

         <typebench> nist_suite </typebench> enters the generic suite loop in
         src/main_file.c, which asks setup_benchmark_hpc for the family's range
         (1..%(count)d) and calls nist_suite_next_function between problems. Each
         problem writes its results under <output_path>/p<id>/run<NN>/.

         THE <problem> BLOCK BELOW IS A PLACEHOLDER AND IS OVERRIDDEN at every
         id: dim, lb and ub are properties of the certified problem, and the
         dimension moves between 2 (misra1a) and 9 (enso) as the sweep runs. The
         values are problem %(pid)d's (%(pname)s, %(pn)d parameters) and exist only
         because the XML validator counts lb/ub against dim during the parse,
         which happens before any setup.

         <vtr> is deliberately loose, and <log_scale> 0 is the plain linear draw
         (1, the log draw, is accepted too), for the reasons each single-problem
         file records. -->
"""

BODY = """\
    <run>
        <typebench> %(typebench)s </typebench>
        <id> %(id)d </id>
        <log_scale> 0 </log_scale>
        <detail_output> 0 </detail_output>
        <verbose> 1 </verbose>
        <hdf5_output> 1 </hdf5_output>
        <json_output> 1 </json_output>
        <seed> %(seed)d </seed>
        <local_search> 1 </local_search>
        <stopping_criteria>
            <maxevaluation> %(maxevaluation)d </maxevaluation>
            <maxtime> %(maxtime)d </maxtime>
            <vtr> %(vtr)s </vtr>
            <n_run> %(n_run)d </n_run>
        </stopping_criteria>
    </run>
    <method name="saCeSS">
        <user_options>
            <weight> default </weight>
            <tolc> default </tolc>
            <prob_bound> default </prob_bound>
            <nstuck_solution> default </nstuck_solution>
        </user_options>
        <global_options>
            <dim_ref> default </dim_ref>
            <ndiverse> default </ndiverse>
            <combination> default </combination>
            <n_stuck> default </n_stuck>
        </global_options>
        <local_options>
            <!--options: "nl2sol.dn2gb", "nl2sol.dn2fb", dhc, misqp-->
            <solver> %(solver)s </solver>
            <tol> 2 </tol>
            <evalmax> 500 </evalmax>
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
        <dim> %(dim)d </dim>
        <ineq> 0 </ineq>
        <neq> 0 </neq>
        <int_var> 0 </int_var>
        <bin_var> 0 </bin_var>
        <lb> %(lb)s </lb>
        <ub> %(ub)s </ub>
    </problem>
</xml>
"""


def body(typebench, id_, box):
    return BODY % {
        "typebench": typebench,
        "id": id_,
        "seed": SEED,
        "maxevaluation": MAXEVALUATION,
        "maxtime": MAXTIME,
        "vtr": VTR_LOOSE,
        "n_run": N_RUN,
        "solver": LOCAL_SOLVER,
        "dim": box.n,
        "lb": vec(box.lb),
        "ub": vec(box.ub),
    }


def single_xml(p):
    head = SINGLE_HEADER % {"id": p.id, "name": p.name, "n": p.n, "m": p.m,
                            "fbst": repr(p.fbst)}
    return "<xml>\n" + head + body("nist", p.id, p)


def suite_xml(problems):
    box = problems[SUITE_PLACEHOLDER_ID - 1]
    head = SUITE_HEADER % {"count": len(problems), "pid": box.id,
                           "pname": box.name, "pn": box.n}
    return "<xml>\n" + head + body("nist_suite", SUITE_PLACEHOLDER_ID, box)


def json_twin(xml_text):
    """The JSON that says the same thing, through the one converter."""
    return gen.dumps(gen.conv_children(list(ET.parse(io.StringIO(xml_text)).getroot())))


# ---------------------------------------------------------------------------
# the files
# ---------------------------------------------------------------------------

def artefacts():
    """[(relative path, exact bytes)] for all 56 files, in generation order."""
    problems = read_problems()
    out = []
    for p in problems:
        stem = os.path.join("inputs", "nist", "nist_%02d_%s" % (p.id, p.name))
        x = single_xml(p)
        out.append((stem + ".xml", x))
        out.append((stem + ".json", json_twin(x)))
    x = suite_xml(problems)
    out.append((os.path.join("inputs", "nist_suite.xml"), x))
    out.append((os.path.join("inputs", "nist_suite.json"), json_twin(x)))
    return out


def read_disk(rel):
    try:
        return io.open(os.path.join(ROOT, rel), encoding="utf-8", newline="").read()
    except IOError:
        return None


def main(argv):
    check = "--check" in argv[1:]
    unknown = [a for a in argv[1:] if a != "--check"]
    if unknown:
        raise SystemExit("gen_nist_inputs: unknown argument %r (only --check)"
                         % unknown[0])

    files = artefacts()
    if check:
        bad = 0
        for rel, want in files:
            got = read_disk(rel)
            if got is None:
                print("MISSING: %s" % rel)
                bad += 1
            elif got != want:
                print("DIFFERS: %s" % rel)
                bad += 1
        print("gen_nist_inputs --check: %d file(s) checked, %d differ"
              % (len(files), bad))
        return 1 if bad else 0

    d = os.path.join(ROOT, "inputs", "nist")
    if not os.path.isdir(d):
        os.makedirs(d)
    for rel, text in files:
        with io.open(os.path.join(ROOT, rel), "w", encoding="utf-8", newline="") as f:
            f.write(text)
    print("gen_nist_inputs: wrote %d files (%d problems, XML + JSON, plus the suite pair)"
          % (len(files), (len(files) - 2) // 2))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
