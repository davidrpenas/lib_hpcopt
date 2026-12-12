#!/usr/bin/env python3
"""XML == JSON parity for the input loader, measured with --dump-config.

The library accepts two input formats. The JSON one (src/input_module/json_input.c)
does not have a parser of its own: it converts the JSON to an in-memory XML
document and hands that to the very same field-mapping code the .xml path uses.
So "the JSON says the same thing as the XML" is exactly the claim that the two
inputs produce the same experiment_total -- and --dump-config prints
experiment_total as sorted key=value lines. Each case below therefore writes an
XML and the JSON that is meant to be its twin, dumps both, and asserts the two
dumps are BYTE-IDENTICAL. A difference names its field instead of showing up as
a different best value three hours into a run.

Two properties this file is careful about:

  * Identity is not enough. Two dumps can agree because both loaders ignored the
    thing under test -- an unparsed <point> is an empty configuration on both
    sides and diffs clean. Every parity case therefore also asserts the CONTENT
    the case exists for (problem.number_init_sol, problem.point[000], its .fx).
  * The error cases assert the exit code and the text, not merely "it failed".
    A JSON that cannot be converted must not reach the solver with a silently
    truncated vector, and the message has to name the item that is wrong.

Usage: python3 validation/test_json_input.py    (needs the CORE binary and its
                                                 runtime environment; runs from
                                                 the repo root, which is where
                                                 lib/misqp/gnu/libmisqp.so is
                                                 resolved from)
Exit 0 iff every assertion passes, 0 with SKIP if the binary is not built.
"""
import json
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import input_harness as H  # noqa: E402  (detect_build)

# $HPCOPT_BIN overrides which binary is measured -- the CMake build's
# bin/paralleltestbed_CORE_cmake, a pinned bin/CORE_*. Default unchanged.
BIN = os.environ.get("HPCOPT_BIN", "./bin/paralleltestbed_CORE")

# The method of both templates. saCeSS on an MPI build; a SEQUENTIAL build
# refuses it with ERROR[32] before it prints anything, so there the twins are
# written with ScatterSearch, which it runs (main() asks the binary which it
# is). No case below depends on the method -- the <parallelization> block stays,
# a sequential build simply does not read it.
METHOD = "saCeSS"

# The value <regenerate> must have when the element is absent or says "default".
#
# Every other <global_options> field uses -1 for "the input did not say", in
# both the with-block and the no-block branch of extract_element_method; -1 is
# also what eSS presets opts1%globaloptions%regenerate to before
# chargeglobaloptions_ overwrites it (scattersearchfunctions.f90:419), and the
# value that leaves default1%globaloptions%regenerate = 3 -- the solver's actual
# default (scattersearchfunctions.f90:359) -- standing. regenerate was the one
# field with no else branch, so what the dump printed was whatever malloc had
# left in the struct.
REGENERATE_DEFAULT = "-1"

FAIL = 0


def say_ok(what):
    print("ok  : %s" % what)


def say_fail(what, detail=""):
    global FAIL
    print("FAIL: %s" % what)
    for line in detail.splitlines()[:12]:
        print("      %s" % line)
    FAIL = 1


# --------------------------------------------------------------------------
# The twins. One template, rendered twice: the XML text and the JSON object are
# written side by side so that a reader can see they say the same thing.
# --------------------------------------------------------------------------
XML_TMPL = """<xml>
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
    <method name="{METHOD}">
        <user_options>
            <weight> default </weight>
        </user_options>
{GLOBAL}        <local_options>
            <solver>{SOLVER}</solver>
            <tol> 2 </tol>
            <evalmax> 10000 </evalmax>
            <iterprint> 0 </iterprint>
            <n1> 1 </n1>
            <n2> 10 </n2>
            <balance> 0.25 </balance>
            <bestx> default </bestx>
{LOCAL}        </local_options>
    </method>
    <parallelization name="cooperative">
        <reception_threshold> 1 </reception_threshold>
        <evals_threshold> 1000 </evals_threshold>
        <mult_num_sendSol> 10 </mult_num_sendSol>
        <minimum_num_sendSol> 20 </minimum_num_sendSol>
        <migration_max_time> 10 </migration_max_time>
{PAR}    </parallelization>
    <problem>
        <dim> {DIM} </dim>
        <ineq> 0 </ineq>
        <neq> 0 </neq>
        <int_var> 0 </int_var>
        <bin_var> 0 </bin_var>
        <lb>{LB}</lb>
        <ub>{UB}</ub>
{POINTS}    </problem>
</xml>
"""

XML_GLOBAL = """        <global_options>
            <dim_ref> default </dim_ref>
            <ndiverse> default </ndiverse>
{GLOBAL_EXTRA}        </global_options>
"""

JSON_GLOBAL = {"dim_ref": "default", "ndiverse": "default"}


def xml_input(dim, points_xml="", with_global=True,
              par_xml="", local_xml="", global_xml="", solver=" dhc ", lb=None):
    """The XML twin. The three *_xml arguments drop extra ELEMENTS into the
    blocks the unknown-element and <finish> cases need to reach; they default to
    "" so every case written before them renders exactly as it did. `solver` is
    the text of <solver>, "" for the roulette cases that need it empty; `lb` the
    text of <lb>, all -5 when None."""
    return XML_TMPL.format(
        DIM=dim,
        LB=lb if lb is not None else ",".join(["-5"] * dim),
        UB=",".join(["5"] * dim),
        POINTS=points_xml,
        GLOBAL=(XML_GLOBAL.format(GLOBAL_EXTRA=global_xml)
                if with_global else ""),
        PAR=par_xml,
        LOCAL=local_xml,
        SOLVER=solver,
        METHOD=METHOD,
    )


def json_input(dim, problem_extra=None, with_global=True,
               par_extra=None, local_extra=None, global_extra=None):
    method = {
        "@name": METHOD,
        "user_options": {"weight": "default"},
    }
    if with_global:
        method["global_options"] = dict(JSON_GLOBAL)
        if global_extra:
            method["global_options"].update(global_extra)
    method["local_options"] = {
        "solver": "dhc", "tol": 2, "evalmax": 10000, "iterprint": 0,
        "n1": 1, "n2": 10, "balance": 0.25, "bestx": "default",
    }
    if local_extra:
        method["local_options"].update(local_extra)
    problem = {
        "dim": dim, "ineq": 0, "neq": 0, "int_var": 0, "bin_var": 0,
        "lb": [-5] * dim, "ub": [5] * dim,
    }
    if problem_extra:
        problem.update(problem_extra)
    doc = {
        "run": {
            "typebench": "noiseBBOB_suite", "id": 101, "log_scale": 1,
            "output": 1, "verbose": 1, "local_search": 1,
            "stopping_criteria": {
                "maxevaluation": 1000, "maxtime": 3,
                "vtr": "-10e10", "n_run": 1,
            },
        },
        "method": method,
        "parallelization": {
            "@name": "cooperative", "reception_threshold": 1,
            "evals_threshold": 1000, "mult_num_sendSol": 10,
            "minimum_num_sendSol": 20, "migration_max_time": 10,
        },
        "problem": problem,
    }
    if par_extra:
        doc["parallelization"].update(par_extra)
    return json.dumps(doc, indent=2) + "\n"


# --------------------------------------------------------------------------
def write(d, name, text):
    path = os.path.join(d, name)
    with open(path, "w") as f:
        f.write(text)
    return path


def dump_split(path):
    """--dump-config <path> -> (rc, stdout, stderr), kept APART.

    The unknown-element warning is on stderr precisely so that it cannot move
    the dump on stdout, and a test that reads the two streams joined together
    cannot tell the difference.

    Decoded with errors="replace" and not by universal_newlines: the dump is the
    parser's output and nothing promises it is text. A dangling
    global_options.delete printed raw heap bytes, and a strict decode turned
    that -- the very defect the <delete> case exists to catch -- into a
    UnicodeDecodeError in the harness instead of a failing assertion naming the
    field."""
    p = subprocess.run([BIN, "--dump-config", path],
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return (p.returncode,
            p.stdout.decode("utf-8", "replace"),
            p.stderr.decode("utf-8", "replace"))


def dump(path):
    """--dump-config <path> -> (rc, stdout+stderr, stdout)"""
    rc, out, err = dump_split(path)
    return rc, out + err, out


def parity(case, d, dim, points_xml, problem_extra, expect_lines,
           local_xml="", local_extra=None, solver=" dhc ", lb_xml=None):
    """XML and its JSON twin must dump the same bytes, and the dump must
    actually contain the lines the case is about."""
    xp = write(d, case + ".xml", xml_input(dim, points_xml, local_xml=local_xml,
                                           solver=solver, lb=lb_xml))
    jp = write(d, case + ".json",
               json_input(dim, problem_extra, local_extra=local_extra))

    rcx, allx, outx = dump(xp)
    rcj, allj, outj = dump(jp)
    if rcx != 0:
        say_fail("%s: the XML twin did not parse (rc=%d)" % (case, rcx), allx)
        return
    if rcj != 0:
        say_fail("%s: the JSON twin did not parse (rc=%d)" % (case, rcj), allj)
        return
    if outx != outj:
        diff = []
        xl, jl = outx.splitlines(), outj.splitlines()
        for k in range(max(len(xl), len(jl))):
            a = xl[k] if k < len(xl) else "<eof>"
            b = jl[k] if k < len(jl) else "<eof>"
            if a != b:
                diff.append("xml: %s" % a)
                diff.append("json: %s" % b)
        say_fail("%s: the two dumps differ" % case, "\n".join(diff))
        return
    missing = [l for l in expect_lines if l not in outx.splitlines()]
    if missing:
        say_fail("%s: the dumps agree but do not contain what the case is about"
                 % case, "\n".join("missing: " + m for m in missing))
        return
    say_ok("%s: XML and JSON dump identically, and %s" % (case, expect_lines[0]))


def expect_error(case, d, text, rc_want, needle, ext=".json"):
    jp = write(d, case + ext, text)
    rc, alltext, _ = dump(jp)
    if rc != rc_want:
        say_fail("%s: exited %d, expected %d" % (case, rc, rc_want), alltext)
        return
    if needle not in alltext:
        say_fail("%s: the message does not name %r" % (case, needle), alltext)
        return
    say_ok("%s: exits %d and the message names %s" % (case, rc, needle))


def main():
    global FAIL, METHOD
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    os.chdir(root)

    if not os.access(BIN, os.X_OK):
        print("SKIP: %s not built" % BIN)
        return 0

    rc, alltext, _ = dump("inputs/bbob_validate.xml")
    if rc == 127:
        print("SKIP: rc=127, the binary could not be loaded (missing library)")
        return 0
    try:
        build = H.detect_build(BIN)
    except RuntimeError as exc:
        say_fail(str(exc))
        return 1
    if build == "seq":
        METHOD = "ScatterSearch"
    print("binary: %s (%s build, twins written with %s)" % (BIN, build, METHOD))

    d = tempfile.mkdtemp(prefix="json_parity_")
    try:
        # (a) a flat array of numbers is the vector of ONE point, exactly as the
        #     comma-separated text of a single <point> is.
        parity("a_one_point", d, 3,
               "        <point>1,2,3</point>\n",
               {"point": [1, 2, 3]},
               ["problem.number_init_sol=1", "problem.point[000]=1,2,3"])

        # (b) an array OF ARRAYS is several points -- one <point> per inner
        #     array. Before this task the inner arrays were dropped silently and
        #     the element came out empty, which the dimension check then
        #     reported as ERROR[37] on a point the user never wrote.
        parity("b_two_points", d, 3,
               "        <point>1,2,3</point>\n        <point>4,5,6</point>\n",
               {"point": [[1, 2, 3], [4, 5, 6]]},
               ["problem.number_init_sol=2",
                "problem.point[000]=1,2,3", "problem.point[001]=4,5,6"])

        # (c) an object item carries the ATTRIBUTES of the element: "@fx" is the
        #     fx="" of <point>, and the reserved key "x" is its text. Before this
        #     task "@fx" was not recognised as an attribute at all, so it became
        #     a child <fx> element and F0 stayed at DBL_MAX.
        parity("c_point_fx", d, 3,
               "        <point fx=\"1.5\">1,2,3</point>\n",
               {"point": [{"@fx": 1.5, "x": [1, 2, 3]}]},
               ["problem.number_init_sol=1", "problem.point[000]=1,2,3",
                "problem.point[000].fx=1.5"])

        # (d) a point shorter than <dim> is the validator's ERROR[37], and the
        #     message has to name WHICH point: here the second one.
        expect_error("d_short_point", d,
                     json_input(2, {"point": [[1, 2], [3]]}),
                     37, "<point> number 2")

        # (e) a bool inside a numeric vector was silently skipped, so <lb> came
        #     out with fewer values than <dim> and the error -- if any -- talked
        #     about the bounds instead of about the item that is wrong.
        bad = json.loads(json_input(3))
        bad["problem"]["lb"] = [1, True]
        expect_error("e_bool_in_lb", d, json.dumps(bad, indent=2),
                     1, "lb[1]")

        # (f) a syntax error has to say WHERE. cJSON reports one as a pointer
        #     into the text and nothing else, so the message used to be "near: "
        #     followed by the rest of the file -- in a 60-line input, most of the
        #     input. The line and column are the newlines before that pointer:
        #     here the 1 that should have been preceded by a colon, line 3,
        #     column 10. The position comes FIRST, file:line:column, so an
        #     editor -- and anything else that reads compiler output -- can
        #     jump to it.
        expect_error("h_syntax", d,
                     '{\n  "run": {\n    "id" 1\n  }\n}\n',
                     1, "h_syntax.json:3:10: JSON parse error")

        # (i) THE EXTENSION IS A NAME, NOT A FORMAT. The dispatch compared the
        #     last five bytes of argv[1] with strcmp, so a file called .JSON --
        #     which is what more than one editor in this tree writes -- went
        #     down the XML path, libxml2 refused the braces, and the report was
        #     "Error in load configuration" with no mention of the extension.
        #     The three spellings have to give the same dump.
        base = json_input(3)
        rc0, all0, out0 = dump(write(d, "i_ext.json", base))
        if rc0 != 0:
            say_fail("i_ext: the .json reference did not parse (rc=%d)" % rc0,
                     all0)
        else:
            for name in ("i_ext.JSON", "i_ext.Json"):
                rc, alltext, out = dump(write(d, name, base))
                if rc != 0:
                    say_fail("%s: did not load as JSON (rc=%d)" % (name, rc),
                             alltext)
                elif out != out0:
                    say_fail("%s: dumps differently from its .json twin" % name,
                             "")
                else:
                    say_ok("%s: loads as JSON and dumps as .json does" % name)

        # (j) TRAILING GARBAGE. cJSON_Parse stops at the end of the first value
        #     and never looks at the rest, so a file holding two documents -- a
        #     merge conflict resolved by keeping both halves, a truncated copy
        #     with the tail of the old one still behind it -- ran the FIRST one
        #     and said nothing about the second. It starts at line 4, column 1.
        expect_error("j_trailing", d,
                     '{\n  "run": {}\n}\n{\n',
                     1, "j_trailing.json:4:1: JSON parse error")

        # (k) SEVENTEEN SIGNIFICANT DIGITS. The JSON->XML conversion printed
        #     numbers with %.15g, which is not enough to name a double: this
        #     coordinate and the one next to it both print as 1.23456789012346,
        #     so the JSON twin of this input reached the solver as a DIFFERENT
        #     point. --dump-config prints %.17g on both sides, which is what
        #     makes the parity diff show it.
        parity("k_precision", d, 3,
               "        <point>1.2345678901234567,2,3</point>\n",
               {"point": [[1.2345678901234567, 2, 3]]},
               ["problem.number_init_sol=1",
                "problem.point[000]=1.2345678901234567,2,3"])

        # (l) A CONTROL CHARACTER IN A VALUE. JSON allows one (raw, as cJSON
        #     reads it, or written as a u-escape); XML 1.0 allows no C0 code
        #     point at all except tab, newline and return. They were
        #     copied into the generated markup verbatim and what came back was
        #     "generated XML failed to parse", which names neither the key nor
        #     the byte.
        ctrl = json_input(3).replace('"vtr": "-10e10"', '"vtr": "\x01"')
        if "\x01" not in ctrl:
            say_fail("l_control: the case could not place the control character",
                     "")
        else:
            expect_error("l_control", d, ctrl, 1, "run.stopping_criteria.vtr")

        # (m) A ROOT THAT IS NOT AN OBJECT. The converter walked the root with
        #     cJSON_ArrayForEach and skipped every child whose ->string was NULL
        #     -- which is every item of an array -- so a JSON array produced
        #     <xml></xml>, an EMPTY configuration, and what reached the user was
        #     the first missing field instead of the shape of the document.
        expect_error("m_root_array", d, "[ ]\n", 1, "root must be an object")

        # (n) AN ELEMENT THE GRAMMAR DOES NOT HAVE IS REPORTED, on both routes.
        #
        #     The parser asks for the elements it knows by name and never looks
        #     at the rest, so a typo was not a failure and was not a warning
        #     either: it was nothing at all, and the run went ahead with the
        #     default for a setting its author believes they changed.
        #     inputs/AMIGO/TEMPLATE_BBOB_noise.xml carried exactly this case --
        #     <max_time> under <parallelization>, where the element the parser
        #     reads is <migration_max_time> -- which is why it is the case used
        #     here.
        #
        #     Three things are asserted, not one:
        #       * the warning is printed, once, naming the element and the block;
        #       * it goes to STDERR and the dump on stdout is byte-for-byte the
        #         dump of the same input without the typo -- the "the dump is a
        #         function of its input" property of block 1p;
        #       * the exit code does not change. An unknown element is reported,
        #         not refused: three shipped inputs have one.
        clean_x = write(d, "n_clean.xml", xml_input(3))
        clean_j = write(d, "n_clean.json", json_input(3))
        typo_x = write(d, "n_typo.xml",
                       xml_input(3, par_xml="        <max_time> 10 </max_time>\n"))
        typo_j = write(d, "n_typo.json",
                       json_input(3, par_extra={"max_time": 10}))

        want_x = "WARNING: unknown element <max_time> in <parallelization> ignored"
        want_j = 'WARNING: unknown key "max_time" in "parallelization" ignored'
        for label, clean, typo, want in (("xml", clean_x, typo_x, want_x),
                                         ("json", clean_j, typo_j, want_j)):
            rc0, out0, err0 = dump_split(clean)
            rc1, out1, err1 = dump_split(typo)
            case = "n_unknown_element (%s)" % label
            if rc0 != 0 or rc1 != 0:
                say_fail("%s: rc %d without the typo, %d with it -- an unknown "
                         "element is a warning, not a refusal" % (case, rc0, rc1),
                         err1)
            elif err1.count(want) != 1:
                say_fail("%s: expected exactly one %r on stderr, saw %d"
                         % (case, want, err1.count(want)), err1)
            elif want in out1:
                say_fail("%s: the warning is on STDOUT, where it changes the dump"
                         % case, out1)
            elif out1 != out0:
                say_fail("%s: the typo changed the dump on stdout" % case,
                         "\n".join(a for a in out1.splitlines()
                                   if a not in out0.splitlines()))
            else:
                say_ok("%s: warned once on stderr, dump unchanged, rc 0" % case)

        # (o) AND THE TWO ROUTES REPORT THE SAME INPUT ONCE EACH, not twice. The
        #     JSON front end converts to XML and hands it to the very code that
        #     makes the XML check, so the obvious implementation says it twice --
        #     the second time as <max_time> in <parallelization>, to an author
        #     who wrote "max_time" in "parallelization" and has no document with
        #     angle brackets in it to look at.
        _, _, err_j = dump_split(typo_j)
        if want_x in err_j:
            say_fail("o_one_message: the JSON route also printed the XML "
                     "spelling of the warning", err_j)
        else:
            say_ok("o_one_message: the JSON route reports keys, not generated "
                   "elements")

        # (p) AN UNKNOWN BLOCK IS REPORTED ONCE, not once per field inside it.
        #     There is nothing to check the inside of a block against when the
        #     block itself is not in the grammar, so recursing would turn one
        #     mistake into a dozen messages naming fields that are only wrong
        #     because their parent is.
        blk = write(d, "p_block.xml",
                    xml_input(3, par_xml="        <migration>\n"
                                         "            <freq> 3 </freq>\n"
                                         "            <size> 9 </size>\n"
                                         "        </migration>\n"))
        rcb, outb, errb = dump_split(blk)
        warned = [l for l in errb.splitlines() if l.startswith("WARNING: unknown")]
        if rcb != 0:
            say_fail("p_unknown_block: rc=%d" % rcb, errb)
        elif warned != ["WARNING: unknown element <migration> in "
                        "<parallelization> ignored"]:
            say_fail("p_unknown_block: expected one message about the block",
                     "\n".join(warned) or "<nothing on stderr>")
        else:
            say_ok("p_unknown_block: the block is named once, its fields are not")

        # (q) <finish> WAS READ AND NEVER VALIDATED, while <solver> right beside
        #     it was. The two are the same thing to the program that uses them:
        #     localsolver.f90 dispatches both through one table, so "nl2sol" --
        #     which is not a solver name, the two real ones being nl2sol.dn2gb
        #     and nl2sol.dn2fb -- matched no branch there and the final
        #     refinement silently did not happen. Every shipped input writes
        #     <finish> inside an XML comment, which is why nothing had hit it.
        expect_error("q_finish_xml", d,
                     xml_input(3, local_xml="            <finish> nl2sol </finish>\n"),
                     13, "<finish>", ext=".xml")
        expect_error("q_finish_json", d,
                     json_input(3, local_extra={"finish": "nl2sol"}),
                     13, "<finish>")

        # ... and a name that IS in the list still loads, on both routes, so the
        #     check is not simply refusing everything.
        parity("q_finish_ok", d, 3, "", None,
               ["local_options.finish=nl2sol.dn2fb"],
               local_xml="            <finish> nl2sol.dn2fb </finish>\n",
               local_extra={"finish": "nl2sol.dn2fb"})

        # (r) <delete> DANGLED. extract_element_method kept
        #     goptions->delete1 = removeSpace(extract_element_uniq(...)) with no
        #     strdup, unlike its neighbours solver and finish, so the member
        #     pointed into a buffer input_release_scratch() frees before
        #     --dump-config reads it back. The dump then printed a different
        #     string on two runs of the SAME input -- which is the property
        #     block 1p exists to assert, failing in the parser and in both
        #     formats equally. Two runs of each route, four dumps, one value.
        seen = {}
        for label, path in (
                ("xml", write(d, "r_delete.xml",
                              xml_input(3, global_xml="            <delete> never </delete>\n"))),
                ("json", write(d, "r_delete.json",
                               json_input(3, global_extra={"delete": "never"})))):
            for run in (1, 2):
                rc, out, err = dump_split(path)
                if rc != 0:
                    say_fail("r_delete (%s, run %d): rc=%d" % (label, run, rc), err)
                    seen = None
                    break
                got = [l for l in out.splitlines()
                       if l.startswith("global_options.delete=")]
                seen["%s#%d" % (label, run)] = got[0] if got else "<no such line>"
            if seen is None:
                break
        if seen:
            values = set(seen.values())
            if values != {"global_options.delete=never"}:
                say_fail("r_delete: the four dumps do not agree on the value",
                         "\n".join("%s -> %s" % (k, seen[k])
                                   for k in sorted(seen)))
            else:
                say_ok("r_delete: global_options.delete=never on two runs of "
                       "both routes")

        # (+) the controller's hardening: <regenerate> has no else branch, so
        #     with the element absent the dump printed uninitialised memory.
        #     Asserted in BOTH branches -- with a <global_options> block that
        #     does not mention it, and with no <global_options> block at all.
        want = "global_options.regenerate=" + REGENERATE_DEFAULT
        for case, with_global in (("f_regen_block", True),
                                  ("g_regen_noblock", False)):
            xp = write(d, case + ".xml", xml_input(3, "", with_global))
            rc, alltext, out = dump(xp)
            if rc != 0:
                say_fail("%s: the input did not parse (rc=%d)" % (case, rc),
                         alltext)
            elif want in out.splitlines():
                say_ok("%s: %s" % (case, want))
            else:
                got = [l for l in out.splitlines()
                       if l.startswith("global_options.regenerate=")]
                say_fail("%s: expected %s" % (case, want),
                         "got: " + (got[0] if got else "<no such line>"))

        # (s) <local_solvers>, in both spellings JSON has for it: the string the
        #     XML writes, and an array of the two names, which json_input.c joins
        #     with a comma. Both must dump exactly as the XML does, canonical
        #     "a,b" with no blanks. Until --dump-config printed the field this
        #     comparison could not fail: both routes agreed by saying nothing.
        for case, value in (("s_local_solvers_string", "dhc, nlopt.SBPLX"),
                            ("s_local_solvers_array", ["dhc", "nlopt.SBPLX"])):
            parity(case, d, 3, "", None,
                   ["local_options.local_solvers=dhc,nlopt.SBPLX",
                    "local_options.solver="],
                   local_xml="            <local_solvers> dhc, nlopt.SBPLX </local_solvers>\n",
                   local_extra={"solver": "", "local_solvers": value},
                   solver="")
        # ...and a pair that is not a pair is ERROR[13] on both routes, in the
        #     same words.
        expect_error("s_three_solvers_xml", d,
                     xml_input(3, local_xml="            <local_solvers> dhc, "
                               "nlopt.SBPLX, cmaes </local_solvers>\n", solver=""),
                     13, "must name exactly two solvers", ext=".xml")
        expect_error("s_three_solvers_json", d,
                     json_input(3, local_extra={"solver": "", "local_solvers":
                                                ["dhc", "nlopt.SBPLX", "cmaes"]}),
                     13, "must name exactly two solvers")

        # (t) A KEY TWICE IN ONE OBJECT, AND AN ARRAY THAT REPEATS ITS ELEMENT
        #     ANYWHERE BUT problem.point, ARE REFUSED BY NAME. cJSON keeps both
        #     copies of a key; the conversion made two elements of them and the
        #     reader chose -- the last <verbose>, the first <run> -- while
        #     Python's json keeps the last of anything. An array of arrays made
        #     <lb> repeat and the bounds were the second vector. Text, not
        #     json.dumps: a dict cannot hold a key twice.
        base = json_input(3)
        expect_error("t_dup_leaf", d,
                     base.replace('"verbose": 1,', '"verbose": 1,\n    "verbose": 0,', 1),
                     1, 'duplicate key "run.verbose"')
        expect_error("t_dup_section", d,
                     base.replace('{\n  "run": {',
                                  '{\n  "run": {"typebench": "noiseBBOB_suite"},\n  "run": {', 1),
                     1, 'duplicate key "run"')
        withfx = json_input(3, {"point": [{"@fx": 1.5, "x": [1, 2, 3]}]})
        expect_error("t_dup_point_attr", d,
                     withfx.replace('"@fx": 1.5,', '"@fx": 1.5,\n          "@fx": 2.5,', 1),
                     1, 'duplicate key "problem.point[0].@fx"')
        nested = json.loads(base)
        nested["problem"]["lb"] = [[-5, -5, -5], [-4, -4, -4]]
        expect_error("t_nested_lb", d, json.dumps(nested, indent=2),
                     1, "problem.lb: an array of arrays or of objects repeats its element")
        nested = json.loads(base)
        nested["method"]["global_options"] = [{"dim_ref": "default"}]
        expect_error("t_nested_section", d, json.dumps(nested, indent=2),
                     1, "method.global_options: an array of arrays or of objects")
        # the one place an array of arrays IS the grammar still repeats
        parity("t_points_still_repeat", d, 3,
               "        <point>1,2,3</point>\n        <point>4,5,6</point>\n",
               {"point": [[1, 2, 3], [4, 5, 6]]},
               ["problem.number_init_sol=2"])

        # (u) COMMENTS. A key beginning with "_" is ignored wherever it is and
        #     whatever it holds -- null and nested arrays included, which would
        #     be refused anywhere else -- and SILENTLY: "_comment" used to become
        #     an element <_comment> that the unknown-key check reported on every
        #     run. The dump must be the dump of the same input without them.
        plain_doc = json.loads(withfx)
        noted = json.loads(withfx)
        noted["_comment"] = "a comment at the root"
        noted["run"]["_note"] = 7
        noted["method"]["local_options"]["_why"] = {"nested": [[1, 2]], "none": None}
        noted["problem"]["point"][0]["_c"] = "inside a point"
        rc0, out0, err0 = dump_split(write(d, "u_plain.json", json.dumps(plain_doc, indent=2)))
        rc1, out1, err1 = dump_split(write(d, "u_noted.json", json.dumps(noted, indent=2)))
        if rc0 != 0 or rc1 != 0:
            say_fail("u_comments: rc %d without the comments, %d with them" % (rc0, rc1),
                     err1)
        elif out1 != out0:
            say_fail("u_comments: the comments changed the dump",
                     "\n".join(l for l in out1.splitlines() if l not in out0.splitlines()))
        elif err1.strip():
            say_fail("u_comments: a comment produced output on stderr", err1)
        else:
            say_ok("u_comments: keys beginning with _ are ignored everywhere, "
                   "silently, whatever they hold")

        # (v) NUMBERS. Four ways the conversion changed a number, or did not
        #     notice one it could not express:
        #   * -0 lost its sign: the integer branch printed (long long)-0.0, so
        #     "lb": [-0.0] reached the parser as +0 and <lb>-0</lb> as -0;
        #   * %.17g wrote 0.1 as 0.10000000000000001 -- the same double, but up
        #     to 24 bytes a coordinate, so a JSON <point> of dim 6000 hit the
        #     100000-byte HPCOPT_POINT_TEXT_MAX that its XML spelling (42000
        #     bytes) is nowhere near;
        #   * 1e400 is past the range of a double; cJSON reads it with strtod as
        #     an infinity without a word, and it reached the parser as "inf" --
        #     accepted as an unbounded side, while <ub>1e400</ub> is ERROR[44];
        #   * 1e-400 is below it, and 1e-310 is subnormal: strtod says ERANGE for
        #     both, the XML route refuses them (ERROR[44]), and cJSON read them as
        #     0 and as a denormal without a word.
        parity("v_negative_zero", d, 3, "", {"lb": [-0.0, -5, -5]},
               ["problem.lb=-0,-5,-5"], lb_xml="-0,-5,-5")
        coords = ["%.4f" % (0.1 + i * 1e-4) for i in range(6000)]
        parity("v_long_point", d, 6000,
               "        <point>%s</point>\n" % ",".join(coords),
               {"point": [float(c) for c in coords]},
               ["problem.number_init_sol=1"])
        expect_error("v_out_of_range_scalar", d,
                     json_input(3).replace('"maxtime": 3', '"maxtime": 1e400', 1),
                     1, "run.stopping_criteria.maxtime: number outside the range of a double")
        big = json.loads(json_input(3))
        big["problem"]["ub"] = "__BIG__"
        expect_error("v_out_of_range_vector", d,
                     json.dumps(big, indent=2).replace('"__BIG__"', "[1e400, 5, 5]"),
                     1, "problem.ub[0]: number outside the range of a double")
        expect_error("v_underflow_scalar", d,
                     json_input(3).replace('"maxtime": 3', '"maxtime": 1e-400', 1),
                     1, "run.stopping_criteria.maxtime: number outside the range of a double")
        tiny = json.loads(json_input(3))
        tiny["problem"]["lb"] = "__TINY__"
        expect_error("v_subnormal_vector", d,
                     json.dumps(tiny, indent=2).replace('"__TINY__"', "[1e-310, -5, -5]"),
                     1, "problem.lb[0]: number outside the range of a double")
        # ...which is what the XML route has always said about the same literal
        expect_error("v_underflow_xml", d,
                     xml_input(3).replace("<maxtime> 3 </maxtime>",
                                          "<maxtime> 1e-400 </maxtime>", 1),
                     44, "<maxtime> is not a number", ext=".xml")
    finally:
        for f in os.listdir(d):
            os.remove(os.path.join(d, f))
        os.rmdir(d)

    if FAIL == 0:
        print("PASS: XML/JSON input parity")
    else:
        print("FAIL: XML/JSON input parity")
    return FAIL


if __name__ == "__main__":
    sys.exit(main())
