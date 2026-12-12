#!/usr/bin/env python3
"""Units of tools/gen_json_inputs.py -- the XML -> JSON generator -- for the
shapes the shipped inputs do not exercise. No binary: block 1u is where the
generated documents meet the parser; this pins the generator's own rules, in
the place where a regression names the rule instead of an input file.

    python3 validation/test_gen_json_inputs.py        # block 1uc
"""
import glob
import json
import os
import subprocess
import sys
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import gen_json_inputs as gen  # noqa: E402
import tree_components as TC  # noqa: E402

# Where the PLANG run configurations are absent (the public snapshot;
# tools/tree_components.py), the counts below leave them out: 25 shipped XML
# inputs, and 28 JSON files (their 25 twins, inputs/json/PLANG.json and the two
# PLANG campaign inputs).
PLANG_XML, PLANG_JSON = 25, 28


def plang_absent(case, what):
    """True when the PLANG inputs are absent and the case leaves them out (said
    and logged); a failure of `case` under HPCOPT_SUITE_REQUIRE_ALL=1."""
    if TC.plang_present(ROOT):
        return False
    case.assertTrue(TC.skip(TC.PLANG, what), "PLANG problems not in this tree")
    return True

MINIMAL = """<xml>
    <run>
        <typebench> {typebench} </typebench>
        <id> {id} </id>
        <log_scale> 0 </log_scale>
        <output> 1 </output>
        <verbose> 0 </verbose>
        <local_search> 1 </local_search>
        <stopping_criteria>
            <maxevaluation> 1e10 </maxevaluation>
            <vtr> -1e30 </vtr>
        </stopping_criteria>
    </run>
    <method name="{method}">
        <local_options>{local}
            <solver> dhc </solver>
        </local_options>
    </method>
    <problem>
        <dim> 2 </dim>
        <ineq> 0 </ineq>
        <neq> 0 </neq>
        <int_var> 0 </int_var>
        <bin_var> 0 </bin_var>
        <lb> {lb} </lb>
        <ub> 5,5 </ub>{extra}
    </problem>
</xml>
"""


def xml_file(**kw):
    vals = dict(typebench="customized", id="1", method="saCeSS", local="", lb="-5,-5", extra="")
    vals.update(kw)
    fd, path = tempfile.mkstemp(suffix=".xml", prefix="gen_units_")
    with os.fdopen(fd, "w") as f:
        f.write(MINIMAL.format(**vals))
    return path


def build(**kw):
    path = xml_file(**kw)
    try:
        notes = []
        return gen.build(path, notes), notes
    finally:
        os.remove(path)


def run_convert(*args):
    return subprocess.run([sys.executable, os.path.join(ROOT, "tools", "gen_json_inputs.py"),
                           "convert"] + list(args), stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True)


class GeneratorUnits(unittest.TestCase):

    def test_a_name_that_looks_like_a_number_stays_text(self):
        # <typebench> 007 </typebench> is a family called 007, not the number 7
        doc, _ = build(typebench="007")
        self.assertEqual(doc["run"]["typebench"], "007")

    def test_numbers_are_still_numbers(self):
        doc, _ = build()
        self.assertEqual(doc["run"]["id"], 1)
        self.assertEqual(doc["problem"]["ub"], [5, 5])
        self.assertEqual(doc["run"]["stopping_criteria"]["maxevaluation"], "1e10")

    def test_a_text_attribute_is_copied_verbatim(self):
        # xmlGetProp hands the parser " saCeSS", which is ERROR[12]; the twin
        # must say the same thing and not quietly repair it
        doc, _ = build(method=" saCeSS")
        self.assertEqual(doc["method"]["@name"], " saCeSS")

    def test_text_inside_a_block_is_dropped_with_a_note(self):
        doc, notes = build(local="\n            <!-- a comment -->>")
        self.assertNotIn("x", doc["method"]["local_options"])
        self.assertEqual(len(notes), 1, notes)
        self.assertIn("method.local_options", notes[0])

    def test_a_repeated_element_other_than_point_is_refused(self):
        with self.assertRaises(ValueError) as cm:
            build(extra="\n        <lb> 1,1 </lb>")
        self.assertIn("<lb>", str(cm.exception))

    def test_points_still_repeat(self):
        doc, _ = build(extra='\n        <point fx="1.5"> 1,2 </point>\n        <point> 3,4 </point>')
        self.assertEqual(doc["problem"]["point"], [{"@fx": 1.5, "x": [1, 2]}, [3, 4]])

    def test_c_number_text_mirrors_sb_put_num(self):
        # the text json_input.c writes for a JSON number, which scalar() relies on
        for value, want in ((37.0, "37"), (-0.0, "-0"), (0.1, "0.1"), (-2.048, "-2.048"),
                            (1.2345678901234567, "1.2345678901234567"),
                            (1.0 / 3, "0.3333333333333333"), (1e15, "1e+15"),
                            (2.5e-7, "2.5e-07"), (-1e100, "-1e+100")):
            self.assertEqual(gen._c_number_text(value), want, value)

    def test_a_negative_zero_stays_text(self):
        # no JSON number keeps the sign through every reader (Python's json
        # turns -0 into the integer 0), so the lexeme is written as a string
        doc, _ = build(lb="-0,-5")
        self.assertEqual(doc["problem"]["lb"], ["-0", -5])

    def test_a_lexeme_outside_the_double_range_stays_text(self):
        # json_input.c refuses such a JSON number (1e400, 1e-400, a subnormal);
        # as text it reaches the loader, which refuses it with ERROR[44] exactly
        # as it refuses the XML -- the twin keeps saying what the XML says
        tiny = "0." + "0" * 400 + "1"
        for lexeme in ("1e400", "-1e400", "1e-400", "1e-310", "4.9406564584124654e-324", tiny):
            self.assertEqual(gen.scalar(lexeme), lexeme, lexeme)
        self.assertEqual(gen.scalar("2.2250738585072014e-308"), 2.2250738585072014e-308)

    def test_an_integer_field_keeps_a_lexeme_strtol_leaves_junk_in(self):
        # hpcopt_int_field reads its text with strtol and refuses what strtol
        # leaves behind, so "7.0", "7e0" and "101.0" are ERROR[44] in the XML.
        # The JSON numbers 7.0 and 7e0 are the double 7, which json_input.c
        # writes "7" and the parser accepts: in an integer field only a plain
        # integer lexeme may become a number. strtol reads 7 out of all three
        # texts, so it takes the field's type to tell them apart.
        for lexeme in ("7.0", "7e0", "101.0", "7.", "-3.0", "7E+0"):
            self.assertEqual(gen.scalar(lexeme, "int"), lexeme, lexeme)
        for lexeme, want in (("7", 7), ("+7", 7), ("007", 7), ("-3", -3)):
            self.assertEqual(gen.scalar(lexeme, "int"), want, lexeme)
        # a double field reads the same lexemes with strtod: numbers there
        self.assertEqual(gen.scalar("7.0", "num"), 7.0)
        # and build() hands scalar() the type of the field it is converting
        doc, _ = build(id="101.0")
        self.assertEqual(doc["run"]["id"], "101.0")

    def test_a_lexeme_below_the_smallest_normal_double_stays_text_when_it_rounds_to_it(self):
        # glibc's strtod says ERANGE for 2.2250738585072012e-308 and returns
        # DBL_MIN (C/logs/glibc_strtod_erange.log): the text is below the
        # smallest normal double and rounds up to it. The XML refuses it with
        # ERROR[44]; float() reads DBL_MIN without a word, so a test made on the
        # value let the twin through as a number the parser accepts. The test
        # is made on the text.
        for lexeme in ("2.2250738585072012e-308", "-2.2250738585072012e-308",
                       "2.2250738585072011e-308", "0." + "0" * 307 + "22250738585072012"):
            self.assertEqual(gen.scalar(lexeme), lexeme, lexeme)
        self.assertEqual(gen.scalar("2.2250738585072014e-308"), 2.2250738585072014e-308)
        self.assertEqual(gen.scalar("0e-400"), 0)        # zero is in the range

    def test_a_lexeme_too_long_for_hpcopt_num_parse_is_kept_as_written(self):
        # hpcopt_num_parse refuses a text of 128 characters or more (its
        # buffer), the blanks around the number included. The twin keeps that
        # text exactly as written, so the refusal -- and the text the message
        # quotes -- is the XML's; one character less is read, and a number.
        refused = " 0." + "1" * 123 + "  "
        self.assertEqual(len(refused), 128)
        self.assertEqual(gen.scalar(refused, "num"), refused)
        self.assertIsInstance(gen.scalar("0." + "1" * 125, "num"), float)
        # an integer field has no such limit: strtol reads any length
        self.assertEqual(gen.scalar("0" * 130 + "7", "int"), 7)
        # the item C reads carries the blank the template writes before it
        doc, _ = build(lb=refused + ",-5")
        self.assertEqual(doc["problem"]["lb"], [" " + refused, -5])

    def test_a_whole_number_from_1e15_up_stays_text(self):
        # json_input.c writes such a number in exponent form ("1e+15"), Python's
        # json in fixed form with a ".0" (1000000000000000.0); neither is what
        # the author wrote, and an integer field refuses both with a different
        # quoted text than the XML's. The author's text is exact on every route.
        for lexeme in ("1e15", "-1e24", "-1E24", "1000000000000000", "2e20"):
            self.assertEqual(gen.scalar(lexeme), lexeme, lexeme)
        self.assertEqual(gen.scalar("999999999999999"), 999999999999999)

    def test_dumps_refuses_what_is_not_json(self):
        # Python's json writes NaN and Infinity, which no JSON reader takes --
        # cJSON included: a file written with one fails to load as a parse error
        for bad in (float("nan"), float("inf"), float("-inf")):
            with self.assertRaises(ValueError):
                gen.dumps({"run": {"stopping_criteria": {"vtr": bad}}})

    def test_every_shipped_xml_but_nist_has_its_twin_managed(self):
        managed = set(gen.shipped_xml())
        if plang_absent(self, "the %d PLANG inputs among the shipped XML" % PLANG_XML):
            self.assertFalse([s for s in managed if TC.is_plang(s)])
            self.assertEqual(len(managed), 96 - PLANG_XML)
        else:
            self.assertEqual(len(managed), 96)
        self.assertFalse([s for s in managed if s.startswith("inputs/nist")])

    def test_the_named_examples_are_exact_twins(self):
        named, left_out = gen.named()
        if left_out:
            plang_absent(self, "the named example %s" % left_out[0][1])
        for src, dst in named:
            with open(os.path.join(ROOT, dst), encoding="utf-8") as f:
                self.assertEqual(gen.dumps(gen.build(os.path.join(ROOT, src))), f.read(), dst)

    def test_twin_path(self):
        self.assertEqual(gen.twin_path("inputs/AMIGO/T.xml"), "inputs/AMIGO/T.json")
        with self.assertRaises(ValueError):
            gen.twin_path("inputs/AMIGO/T.json")

    def test_convert_writes_what_build_returns(self):
        src = xml_file(typebench="007")
        try:
            p = run_convert(src, "-")
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertEqual(json.loads(p.stdout), gen.build(src))
        finally:
            os.remove(src)

    def test_the_input_layer_is_written_with_unix_line_endings(self):
        # Four files of this layer were written from Windows with CRLF line
        # endings and committed that way. For tools/derive_input.py, which is
        # executable, it made the #! line ask for "python3\r", which does not
        # exist. The layer is listed by pattern, so a new file is covered from
        # the commit that adds it; the shipped XML inputs are not in it (three
        # circadian templates have had CRLF since they were added).
        patterns = ("src/input_module/*.[ch]", "src/dump_config.c", "include/input/*.h",
                    "tools/input_fields.py", "tools/gen_json_inputs.py",
                    "tools/gen_campaign_json.py", "tools/gen_nist_inputs.py",
                    "tools/derive_input.py", "validation/input_harness.py",
                    "validation/test_input_*", "validation/test_json_*",
                    "validation/test_gen_json_inputs.py", "validation/test_derive_input.py",
                    "validation/test_dump_*", "validation/job_json_xml_e2e.sh",
                    "inputs/**/*.json", "docs/json_input.md")
        files = sorted(set(f for p in patterns
                           for f in glob.glob(os.path.join(ROOT, p), recursive=True)))
        if plang_absent(self, "the %d PLANG JSON files of the input layer" % PLANG_JSON):
            self.assertGreater(len(files), 150 - PLANG_JSON)
        else:
            self.assertGreater(len(files), 150)
        with_cr = []
        for f in files:
            with open(f, "rb") as fh:
                if b"\r" in fh.read():
                    with_cr.append(os.path.relpath(f, ROOT))
        self.assertEqual(with_cr, [])

    def test_convert_never_writes_over_an_xml(self):
        # `convert X.xml X.xml` replaced the input with its own JSON twin and
        # exited 0. A destination that is the source, under any spelling of
        # its path, or that ends in .xml is refused, and nothing is written.
        src = xml_file()
        d, base = os.path.split(src)
        other = os.path.join(d, "gen_units_other.XML")
        try:
            with open(src, "rb") as f:
                before = f.read()
            for dst in (src, os.path.join(d, ".", base), other):
                p = run_convert(src, dst)
                self.assertEqual(p.returncode, 2, dst)
                self.assertIn("never written over", p.stderr)
                self.assertEqual(p.stdout, "")
            with open(src, "rb") as f:
                self.assertEqual(f.read(), before)
            self.assertFalse(os.path.exists(other))
            # the same source to a .json, or to stdout, is what convert is for
            self.assertEqual(run_convert(src, "-").returncode, 0)
        finally:
            for p in (src, other):
                if os.path.exists(p):
                    os.remove(p)

    def test_convert_refuses_what_it_cannot_express(self):
        src = xml_file(extra="\n        <lb> 1,1 </lb>")
        try:
            p = run_convert(src, "-")
            self.assertEqual(p.returncode, 1)
            self.assertIn("<lb>", p.stderr)
            self.assertEqual(p.stdout, "")
        finally:
            os.remove(src)


if __name__ == "__main__":
    unittest.main(verbosity=2)
