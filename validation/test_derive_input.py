#!/usr/bin/env python3
"""tools/derive_input.py: its rules, and the sed drivers it replaces.

TWO PARTS.
  * Units (no binary): a path outside the grammar is refused, a missing section
    is created, the template's key order is kept, a numeric field gets a JSON
    number exactly when tools/gen_json_inputs.py would write one, a name keeps
    its text, --set-json takes a literal, --unset removes, a comment key may be
    set anywhere.
  * Parity with the drivers. For twelve configurations of the two 2026-09-29
    campaign drivers (run_case.sh of the 12-process COSHADE campaign and
    run_arm.sh of the sequential shade campaign; the drivers are not in this
    repository), the XML their sed lines derive from the XML template and the
    JSON this tool derives from the template's shipped twin, with the same
    settings by name, must dump identically. The sed expressions are copied
    VERBATIM from those drivers below, with the shell variables as arguments, so that "the tool does what the
    drivers did" is measured. run_case.sh configurations need an MPI binary
    ($HPCOPT_BIN), run_arm.sh ones a sequential one ($HPCOPT_SEQ_BIN); a half
    without its binary is reported as not checked.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "validation"))
import derive_input as D      # noqa: E402
import input_harness as H     # noqa: E402
import tree_components as TC  # noqa: E402

TOOL = os.path.join(ROOT, "tools", "derive_input.py")
TEMPLATE = {"run": {"typebench": "customized", "id": 1, "output": 1,
                    "stopping_criteria": {"maxevaluation": "1e10", "vtr": 0}},
            "method": {"@name": "saCeSS"},
            "problem": {"dim": 2}}


def run_tool(template, *args):
    fd, tpath = tempfile.mkstemp(suffix=".json", prefix="derive_")
    with os.fdopen(fd, "w") as f:
        json.dump(template, f)
    try:
        p = subprocess.run([sys.executable, TOOL, tpath, "-"] + list(args),
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                           universal_newlines=True)
        return p.returncode, (json.loads(p.stdout) if p.returncode == 0 else None), p.stderr
    finally:
        os.remove(tpath)


class DeriveUnits(unittest.TestCase):

    def test_a_number(self):
        rc, doc, _ = run_tool(TEMPLATE, "--set", "run.stopping_criteria.maxtime=10800")
        self.assertEqual(rc, 0)
        self.assertEqual(doc["run"]["stopping_criteria"]["maxtime"], 10800)

    def test_a_lexeme_json_cannot_hold_stays_text(self):
        rc, doc, _ = run_tool(TEMPLATE, "--set", "run.stopping_criteria.maxevaluation=2e3",
                              "--set", "problem.lb=-5d0,-5d0")
        self.assertEqual(doc["run"]["stopping_criteria"]["maxevaluation"], "2e3")
        self.assertEqual(doc["problem"]["lb"], ["-5d0", "-5d0"])

    def test_an_integer_field_keeps_a_text_strtol_would_refuse(self):
        # as on the XML side, where <n_run> 7.0 </n_run> is ERROR[44]: a JSON
        # number 7.0 would reach the parser as "7" and be accepted
        rc, doc, _ = run_tool(TEMPLATE, "--set", "run.stopping_criteria.n_run=7.0",
                              "--set", "run.id=3")
        self.assertEqual(rc, 0)
        self.assertEqual(doc["run"]["stopping_criteria"]["n_run"], "7.0")
        self.assertEqual(doc["run"]["id"], 3)

    def test_a_name_keeps_its_text(self):
        rc, doc, _ = run_tool(TEMPLATE, "--set", "run.typebench=007",
                              "--set", "method.@name=coshade")
        self.assertEqual((doc["run"]["typebench"], doc["method"]["@name"]), ("007", "coshade"))

    def test_an_unknown_path_is_refused(self):
        rc, doc, err = run_tool(TEMPLATE, "--set", "run.maxTime=5")
        self.assertEqual(rc, 2)
        self.assertIn("run.maxTime is not a field", err)

    def test_a_missing_section_is_created(self):
        rc, doc, _ = run_tool(TEMPLATE, "--set", "method.local_options.solver=dhc")
        self.assertEqual(doc["method"]["local_options"], {"solver": "dhc"})

    def test_the_order_of_the_template_is_kept(self):
        rc, doc, _ = run_tool(TEMPLATE, "--set", "run.seed=7", "--set", "run.id=2")
        self.assertEqual(list(doc["run"]), ["typebench", "id", "output", "stopping_criteria", "seed"])

    def test_unset(self):
        rc, doc, _ = run_tool(TEMPLATE, "--unset", "run.output")
        self.assertNotIn("output", doc["run"])
        rc, doc, err = run_tool(TEMPLATE, "--unset", "run.seed")
        self.assertEqual(rc, 2)
        self.assertIn("run.seed is not in the template", err)

    def test_set_json(self):
        rc, doc, _ = run_tool(TEMPLATE, "--set-json",
                              'method.local_options.local_solvers=["dhc", "nlopt.SBPLX"]')
        self.assertEqual(doc["method"]["local_options"]["local_solvers"], ["dhc", "nlopt.SBPLX"])

    # --set-json takes a JSON literal, and with it what the tool promises for
    # --set: a typo is an error here, not a setting the run silently lacks, and
    # what it writes is JSON the binary reads. Python's json.loads alone keeps
    # the last of two equal keys, reads NaN and Infinity, and checks no key.

    def test_set_json_refuses_nan_and_infinity(self):
        # json.dumps then wrote "vtr": -Infinity, which cJSON refuses as a
        # parse error: the derived input did not load at all
        for literal in ("-Infinity", "Infinity", "NaN", "[1, NaN]"):
            rc, doc, err = run_tool(TEMPLATE, "--set-json", "run.stopping_criteria.vtr=" + literal)
            self.assertEqual(rc, 2, literal)
            self.assertIn("is not JSON", err)

    def test_set_json_refuses_a_key_twice(self):
        # the second "tol" silently won, and one setting of the two was lost
        rc, doc, err = run_tool(TEMPLATE, "--set-json",
                                'method.local_options={"solver": "dhc", "tol": 2, "tol": 3}')
        self.assertEqual(rc, 2)
        self.assertIn("'tol' twice", err)

    def test_set_json_refuses_a_key_outside_the_grammar(self):
        # {"solvr": "dhc"} gave a run with no local solver and only a WARNING
        # from the binary; inside a point object the keys are @fx and x
        for setting, where in (('method.local_options={"solvr": "dhc"}',
                                "method.local_options.solvr"),
                               ('method={"@name": "saCeSS", "local_options": {"n1": 1, "nn2": 2}}',
                                "method.local_options.nn2"),
                               ('problem.point=[[1, 2], {"fx": 1, "x": [3, 4]}]',
                                "problem.point[1].fx"),
                               ('run.stopping_criteria.vtr={"x": 5, "@unit": "s"}',
                                "run.stopping_criteria.vtr.@unit")):
            rc, doc, err = run_tool(TEMPLATE, "--set-json", setting)
            self.assertEqual(rc, 2, setting)
            self.assertIn(where, err)

    def test_set_json_refuses_null_and_a_block_that_is_not_an_object(self):
        for setting, where in (("run.verbose=null", "run.verbose"),
                               ('problem.lb=[1, null]', "problem.lb[1]"),
                               ("method.local_options=5", "method.local_options")):
            rc, doc, err = run_tool(TEMPLATE, "--set-json", setting)
            self.assertEqual(rc, 2, setting)
            self.assertIn(where, err)

    def test_set_json_accepts_what_the_grammar_has(self):
        # comments anywhere, holding anything; a point object; a field as {"x": ...}
        rc, doc, err = run_tool(
            TEMPLATE,
            "--set-json", 'method.local_options={"_why": {"a": null}, "solver": "dhc", "tol": 2}',
            "--set-json", 'problem.point=[{"@fx": 1.5, "x": [1, 2], "_n": 1}, [3, 4]]',
            "--set-json", 'run.stopping_criteria.n_run={"x": 3}')
        self.assertEqual(rc, 0, err)
        self.assertEqual(doc["method"]["local_options"]["tol"], 2)
        self.assertEqual(doc["problem"]["point"][1], [3, 4])

    def test_a_template_with_nan_is_refused(self):
        rc, doc, err = run_tool({"run": {"stopping_criteria": {"vtr": float("nan")}}},
                                "--set", "run.id=1")
        self.assertEqual(rc, 2)
        self.assertIn("is not JSON", err)

    def test_it_runs_as_a_program(self):
        # the tool is executable and its #! line names python3; written with
        # CRLF line endings, that line asked the kernel for "python3\r"
        p = subprocess.run([TOOL, "--help"], stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("--set-json", p.stdout)

    def test_a_comment_anywhere(self):
        rc, doc, _ = run_tool(TEMPLATE, "--set", "_campaign=C4", "--set", "run._why=budget")
        self.assertEqual((doc["_campaign"], doc["run"]["_why"]), ("C4", "budget"))


# ---------------------------------------------------------------- the drivers
SEED, MAXT = 20260903, 10800


def sed_run_case(lson, mname, solver, pair):
    return ["-e", "s#<output>[^<]*</output>#<output> 0 </output>#",
            "-e", "s#<local_search>[^<]*</local_search>#<local_search> %s </local_search>#" % lson,
            "-e", "s#<maxtime>[^<]*</maxtime>#<maxtime> %s </maxtime>#" % MAXT,
            "-e", "s#<vtr>[^<]*</vtr>#<vtr> -1e100 </vtr>#",
            "-e", 's#<method name="[^"]*">#<method name="%s">#' % mname,
            "-e", "s#<solver>[^<]*</solver>#<solver> %s </solver>%s#"
                  % (solver, "<local_solvers> %s </local_solvers>" % pair if pair else ""),
            "-e", "s#<verbose>#<seed> %s </seed>\\n        <hdf5_output> 1 </hdf5_output>"
                  "\\n        <logfile> 0 </logfile>\\n        <verbose>#" % SEED]


def sed_run_arm(lson, mname, solver, pair):
    return ["-e", "s#<output>[^<]*</output>#<output> 0 </output>#",
            "-e", "s#<local_search>[^<]*</local_search>#<local_search> %s </local_search>#" % lson,
            "-e", "s#<maxtime>[^<]*</maxtime>#<maxtime> %s </maxtime>#" % MAXT,
            "-e", "s#<vtr>[^<]*</vtr>#<vtr> -1e100 </vtr>#",
            "-e", 's#<method name="[^"]*">#<method name="%s">#' % mname,
            "-e", "s#<solver>[^<]*</solver>#<solver>%s</solver>%s#"
                  % (solver, "<local_solvers> %s </local_solvers>" % pair if pair else ""),
            "-e", "s#<n1>[^<]*</n1>#<n1> 10 </n1>#",
            "-e", "s#<balance>[^<]*</balance>#<balance> 0.5 </balance>#",
            "-e", "s#<verbose>#<seed> %s </seed>\\n        <hdf5_output> 1 </hdf5_output>"
                  "\\n        <logfile> 0 </logfile>\\n        <verbose>#" % SEED]


def derive_sets(style, lson, mname, solver, pair):
    sets = ["run.output=0", "run.local_search=%d" % lson,
            "run.stopping_criteria.maxtime=%d" % MAXT, "run.stopping_criteria.vtr=-1e100",
            "method.@name=%s" % mname, "method.local_options.solver=%s" % solver,
            "run.seed=%d" % SEED, "run.hdf5_output=1", "run.logfile=0"]
    if pair:
        sets.append("method.local_options.local_solvers=%s" % pair)
    if style == "arm":
        sets += ["method.local_options.n1=10", "method.local_options.balance=0.5"]
    return sets


# (problem, template, method, solver, pair, local search) as the two drivers' tables give them
RUN_CASE = [
    ("AMIGO:B1",          "inputs/AMIGO/TEMPLATE_B1_SACESS.xml", "coshade", "", "dhc, nl2sol.dn2fb", 1),
    ("AMIGO:B2",          "inputs/AMIGO/TEMPLATE_B2_SACESS.xml", "saCeSS", "dhc", "", 1),
    ("AMIGO:B3",          "inputs/AMIGO/TEMPLATE_B3_SACESS.xml", "saCeSS", "nl2sol.dn2fb", "", 1),
    ("AMIGO:B6",          "inputs/AMIGO/TEMPLATE_B6_SACESS.xml", "coshade", "dhc", "", 0),
    ("PETAB:PLANG_3.0.0", "inputs/PEtab_PL_v3_0_0_SACESS.xml",   "saCeSS", "nl2sol.dn2gb", "", 1),
    ("PETAB:PLANG_4.0.0", "inputs/PEtab_PL_v4_0_0_SACESS.xml",   "coshade", "", "dhc, nl2sol.dn2gb", 1),
    ("VEP:VEP1",          "inputs/Python_P1.xml",                "saCeSS", "dhc", "", 1),
    ("VEP:VEP5",          "inputs/Python_P5.xml",                "coshade", "", "dhc, nl2sol.dn2gb", 1),
]
RUN_ARM = [
    ("AMIGO:B2",          "inputs/AMIGO/TEMPLATE_B2_SACESS.xml", "ScatterSearch", "dhc", "", 1),
    ("AMIGO:B4",          "inputs/AMIGO/TEMPLATE_B4_SACESS.xml", "shade", "", "dhc, nl2sol.dn2gb", 1),
    ("PETAB:PLANG_3.2.0", "inputs/PEtab_PL_v3_2_0_SACESS.xml",   "shade", "nl2sol.dn2gb", "", 1),
    ("VEP:VEP2",          "inputs/Python_P2.xml",                "ScatterSearch", "dhc", "", 0),
]


def binaries():
    """(MPI binary, sequential binary), each None when there is none.
    $HPCOPT_BIN is ASKED which build it is -- a ctest run of a gnu-seq CMake
    build hands this script a sequential binary there, which can measure the
    run_arm.sh half and must not be given the saCeSS/coshade one -- and
    $HPCOPT_SEQ_BIN names a sequential binary next to an MPI one (the gate)."""
    mpi = seq = None
    main = os.environ.get("HPCOPT_BIN", "./bin/paralleltestbed_CORE")
    if os.access(main, os.X_OK):
        try:
            build = H.detect_build(main)
        except RuntimeError:
            build = None
        if build == "mpi":
            mpi = main
        elif build == "seq":
            seq = main
    extra = os.environ.get("HPCOPT_SEQ_BIN", "")
    if seq is None and extra and os.access(extra, os.X_OK):
        seq = extra
    return mpi, seq


def driver_parity():
    """[(label, verdict)], verdict 'ok', 'not checked: ...' or 'FAIL: ...'.
    The working directory is removed afterwards: it used to stay behind, one
    derive_parity_* in the login node's /tmp per run of block 1ud."""
    work = tempfile.mkdtemp(prefix="derive_parity_")
    try:
        return _driver_parity(work)
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _driver_parity(work):
    out = []
    mpi, seq = binaries()
    for style, table, binary in (("case", RUN_CASE, mpi), ("arm", RUN_ARM, seq)):
        for prob, tmpl, mname, solver, pair, lson in table:
            label = "run_%s.sh %s %s %s" % (style, prob, mname, solver or "roulette over [%s]" % pair)
            if TC.is_plang(tmpl) and not TC.plang_present(ROOT):
                if TC.skip(TC.PLANG, label):
                    out.append((label, "not checked: PLANG problems not in this tree"))
                else:
                    out.append((label, "FAIL: PLANG problems not in this tree, and HPCOPT_SUITE_REQUIRE_ALL=1"))
                continue
            if binary is None:
                out.append((label, "not checked: no %s binary" % ("MPI" if style == "case" else "sequential")))
                continue
            sed = (sed_run_case if style == "case" else sed_run_arm)(lson, mname, solver, pair)
            xml = os.path.join(work, "x.xml")
            with open(xml, "w") as f:
                subprocess.run(["sed"] + sed + [tmpl], stdout=f, check=True)
            js = os.path.join(work, "j.json")
            args = [sys.executable, TOOL, os.path.splitext(tmpl)[0] + ".json", js]
            for s in derive_sets(style, lson, mname, solver, pair):
                args += ["--set", s]
            p = subprocess.run(args, stderr=subprocess.PIPE, universal_newlines=True)
            if p.returncode != 0:
                out.append((label, "FAIL: derive_input exited %d: %s" % (p.returncode, p.stderr.strip())))
                continue
            rcx, ox, ex = H.dump(binary, xml)
            rcj, oj, ej = H.dump(binary, js)
            if rcx != 0 or rcj != 0:
                out.append((label, "FAIL: rc xml %d, json %d: %s" % (rcx, rcj, H.text(ex + ej)[:200])))
            elif ox != oj or H.stderr_signature(ex) != H.stderr_signature(ej):
                out.append((label, "FAIL: the dumps differ\n" + H.first_differences(ox, oj)))
            elif "run.seed=%d" % SEED not in H.text(ox).splitlines():
                out.append((label, "FAIL: the seed is not in the dump"))
            else:
                out.append((label, "ok"))
    return out


def main():
    os.chdir(ROOT)
    units = unittest.TextTestRunner(verbosity=1).run(
        unittest.defaultTestLoader.loadTestsFromTestCase(DeriveUnits))
    fail = 0 if units.wasSuccessful() else 1
    for label, verdict in driver_parity():
        print("%s: %s" % ("ok  " if verdict == "ok" else ("note" if verdict.startswith("not") else "FAIL"),
                          label + ("" if verdict == "ok" else " -- " + verdict)))
        if verdict.startswith("FAIL"):
            fail = 1
    print("PASS: derive_input" if not fail else "FAIL: derive_input")
    return fail


if __name__ == "__main__":
    sys.exit(main())
