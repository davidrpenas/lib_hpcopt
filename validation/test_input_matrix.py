#!/usr/bin/env python3
"""The field-mutation matrix: every field of the input grammar, mutated, on both routes.

WHAT IT CLAIMS. For each of the 67 fields of tools/input_fields.py and the 8
sections, the same mutation is written as an XML input and as a JSON input,
both are dumped with --dump-config, and the two must agree on everything the
program says: the exit code, stdout (the dump, or the ERROR lines printed
there) and stderr (input_harness.stderr_signature makes the two spellings of
the unknown-field warning one line). The mutations are the ones an author
makes: the field left out, left empty, given another valid value, an invalid
one, "default"; and on the JSON side the spellings only JSON has -- a number,
an array, true, {"x": ...} -- next to the XML text each must equal.

THE THIRD ROUTE. The XML of every pair is also converted by
tools/gen_json_inputs.py -- the generator of the shipped twins and of
`convert` -- and that twin must agree with the XML on the same three things.
A twin that loads where its XML is refused, or the reverse, is a JSON input
that says something its XML does not; the cases that would show it are the
lexemes a JSON number cannot carry: "7.0" in an integer field, a literal
below the smallest normal double that rounds up to it, a text too long for
the parser's number buffer.

WHAT IT ALSO ASSERTS. Agreement alone is not enough: two routes that both
ignore a field agree. So a case carries what the TABLE says must happen where
the table says something -- a required field absent exits with its ERROR[nn]
(ABSENT_RC, cross-checked against the table's `required` column), a numeric
field given text is ERROR[44] and the message names the element the author
wrote, a field left empty exits as empty_rc() says (ERROR[44] for every
number), "default" parses exactly where accepts_default() says, a valid value
that parses appears in the dump under its key -- and a case that names a dump
line must exit 0, or it fails. And the JSON-only refusals --
null, a repeating array, a key twice, a number past the range of a double, a
boolean among coordinates, a control character, a key that cannot be an
element name -- exit 1 naming the JSON path; except inside a key the grammar
does not have, whose content is never examined: it is warned about and
ignored whatever it holds, as the XML route ignores an element it does not
know, and the dump is the base input's.

No benchmark and no MPI: --dump-config returns before MPI_Init. About 550
cases, three dumps each, ~40 s on a login node. A sequential binary is detected
and measured with ScatterSearch and without <parallelization>, which it does
not parse.

Usage: python3 validation/test_input_matrix.py   (CORE binary and its runtime;
$HPCOPT_BIN picks the binary)
"""
import copy
import json
import os
import shutil
import sys
import tempfile
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape, quoteattr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, os.path.join(ROOT, "validation"))
import gen_json_inputs as gen               # noqa: E402
import input_fields as F                     # noqa: E402
import input_harness as H                    # noqa: E402
from test_dump_completeness import dump_key  # noqa: E402

BIN = os.environ.get("HPCOPT_BIN", "./bin/paralleltestbed_CORE")

OMIT = object()     # the JSON writes the key, the XML twin has no element (a comment)
ABSENT = object()   # both routes leave the key out


class V(object):
    """One leaf in its two spellings: the text of the XML element (OMIT: no
    element; None: no XML twin, a JSON-only case; for problem.point a list of
    (fx or None, text)) and the JSON value (a Raw for JSON no Python value
    produces)."""
    __slots__ = ("xml", "json")

    def __init__(self, xml, json_value):
        self.xml = xml
        self.json = json_value


class Raw(object):
    """JSON text spliced in verbatim: 1e400, or '"0", "verbose": "1"' to write a
    key twice."""
    __slots__ = ("text",)

    def __init__(self, text):
        self.text = text


def T(text):
    """the same text on both routes -- what every leaf of the base input is"""
    return V(text, text)


def leaves(pairs):
    return dict((k, T(v)) for k, v in pairs)


def base_doc(build):
    """The all-fields input: every section and every field the parser reads."""
    doc = {
        "run": leaves([("typebench", "customized"), ("id", "0"), ("log_scale", "0"),
                       ("detail_output", "1"), ("hdf5_output", "0"), ("json_output", "0"),
                       ("logfile", "1"), ("verbose", "0"), ("seed", "12345"),
                       ("local_search", "1")]),
        "method": {"@name": T("saCeSS" if build == "mpi" else "ScatterSearch")},
        "parallelization": {"@name": T("cooperative")},
        "problem": leaves([("dim", "4"), ("ineq", "3"), ("neq", "0"), ("int_var", "3"),
                           ("bin_var", "0"), ("lb", "0,0,0,0"), ("ub", "10,10,10,10"),
                           ("cl", "-inf,-inf,-inf"), ("cu", "8,10,5")]),
    }
    doc["run"]["stopping_criteria"] = leaves([("maxevaluation", "1000"), ("maxtime", "60"),
                                              ("vtr", "-1e30"), ("n_run", "2")])
    doc["method"]["user_options"] = leaves([
        ("weight", "1"), ("tolc", "1e-5"), ("prob_bound", "0.5"),
        ("nstuck_solution", "20"), ("strategy", "2"), ("inter_save", "0")])
    doc["method"]["global_options"] = leaves([
        ("dim_ref", "8"), ("ndiverse", "40"), ("initiate", "1"), ("combination", "2"),
        ("regenerate", "3"), ("delete", "never"), ("intens", "10"), ("tolf", "1e-4"),
        ("diverse_criteria", "1"), ("tolx", "1e-3"), ("n_stuck", "5")])
    doc["method"]["local_options"] = leaves([
        ("solver", "dhc"), ("finish", "dhc"), ("tol", "2"), ("iterprint", "0"), ("n1", "1"),
        ("n2", "10"), ("balance", "0.25"), ("evalmax", "500"), ("bestx", "0"),
        ("merit_filter", "1"), ("distance_filter", "1"), ("thfactor", "0.2"),
        ("maxdistfactor", "0.1"), ("wait_maxdist_limit", "20"), ("wait_th_limit", "20")])
    doc["parallelization"].update(leaves([
        ("reception_threshold", "1"), ("evals_threshold", "500"), ("mult_num_sendSol", "10"),
        ("minimum_num_sendSol", "20"), ("migration_max_time", "10")]))
    doc["problem"]["point"] = V([("-40.9575", "3,4,5,1"), (None, "1,2,3,4")],
                                [{"@fx": "-40.9575", "x": "3,4,5,1"}, {"x": "1,2,3,4"}])
    if build == "seq":
        del doc["parallelization"]       # a sequential build does not parse the block
    return doc


def to_xml(doc):
    out = ["<xml>\n"]

    def emit(name, node, depth):
        pad = "    " * depth
        if isinstance(node, V):
            if node.xml is OMIT:
                return
            if name == "point":
                for fx, text in node.xml:
                    attr = "" if fx is None else " fx=%s" % quoteattr(fx)
                    out.append("%s<point%s>%s</point>\n" % (pad, attr, escape(text)))
            else:
                out.append("%s<%s>%s</%s>\n" % (pad, name, escape(node.xml), name))
            return
        attrs = "".join(" %s=%s" % (k[1:], quoteattr(v.xml)) for k, v in node.items()
                        if k.startswith("@") and v.xml is not OMIT)
        out.append("%s<%s%s>\n" % (pad, name, attrs))
        for k, v in node.items():
            if not k.startswith("@"):
                emit(k, v, depth + 1)
        out.append("%s</%s>\n" % (pad, name))

    for k, v in doc.items():
        emit(k, v, 1)
    out.append("</xml>\n")
    return "".join(out)


def to_json(doc):
    raws = []

    def conv(node):
        if isinstance(node, V):
            if isinstance(node.json, Raw):
                raws.append(node.json.text)
                return "\x00raw%d\x00" % (len(raws) - 1)
            return node.json
        return dict((k, conv(v)) for k, v in node.items())

    text = json.dumps(conv(doc), indent=2)
    for i, raw in enumerate(raws):
        text = text.replace(json.dumps("\x00raw%d\x00" % i), raw, 1)
    return text + "\n"


class Case(object):
    def __init__(self, kind, label, edits, rc=None, needle=None, line=None,
                 json_only=False, same_as_base=False):
        self.kind, self.label, self.edits = kind, label, edits
        self.rc, self.needle, self.line = rc, needle, line
        self.json_only, self.same_as_base = json_only, same_as_base


def apply(base, edits):
    doc = copy.deepcopy(base)
    for section, key, value in edits:
        node = doc
        for part in section.split(".") if section else ():
            node = node[part]
        if value is ABSENT:
            node.pop(key, None)
        else:
            node[key] = value
    return doc


# What an ABSENT field exits with (input_module.c); every other absent field
# parses. check_table() requires this to be the table's `required` column.
ABSENT_RC = {
    ("", "run"): 28, ("", "method"): 29, ("", "problem"): 34, ("", "parallelization"): 27,
    ("run", "typebench"): 17, ("run", "id"): 18, ("run", "log_scale"): 20,
    ("run", "detail_output"): 21, ("run", "output"): 21,   # "either": the base writes only detail_output
    ("run", "verbose"): 22, ("run", "local_search"): 23, ("run", "stopping_criteria"): 42,
    ("run.stopping_criteria", "maxevaluation"): 19, ("run.stopping_criteria", "vtr"): 30,
    ("method", "@name"): 13, ("parallelization", "@name"): 13,
    ("problem", "dim"): 35, ("problem", "ineq"): 24, ("problem", "neq"): 24,
    ("problem", "int_var"): 25, ("problem", "bin_var"): 26,
    ("problem", "ub"): 36, ("problem", "lb"): 38,
    ("problem", "cl"): 38, ("problem", "cu"): 38,   # required together: the base has <ineq> 3
}
CONDITIONAL = (("problem", "cl"), ("problem", "cu"))

# What a section given as an EMPTY object exits with: the first field it reads.
EMPTY_SECTION_RC = {("", "run"): 17, ("run", "stopping_criteria"): 19, ("", "method"): 13,
                    ("", "parallelization"): 13, ("", "problem"): 25}

# The edits a field needs before its own mutation means anything.
CONTEXT = {
    ("run", "output"): [("run", "detail_output", ABSENT)],          # detail_output wins over it
    ("method.local_options", "local_solvers"): [("method.local_options", "solver", T(""))],
}

VALID_INT = {"combination": "1", "dim": "+4", "ineq": "+3", "logfile": "0",
             "log_search": "1"}   # "7" for the rest; log_search is 0 or 1 (ERROR[44] otherwise)
FLAG_INTS = ("detail_output", "output", "verbose", "hdf5_output", "json_output", "logfile",
             "local_search", "log_scale", "log_search", "iterprint", "bestx", "merit_filter",
             "distance_filter")
VALID_STR = {("run", "typebench"): "noiseBBOB", ("method.global_options", "delete"): "always",
             ("method.local_options", "solver"): "nlopt.SBPLX",
             ("method.local_options", "finish"): "nl2sol.dn2fb",
             ("parallelization", "@name"): "island"}
INVALID_STR_RC = {("run", "typebench"): 0, ("method.global_options", "delete"): 0,
                  ("method.local_options", "solver"): 13, ("method.local_options", "finish"): 13,
                  ("method", "@name"): 12, ("parallelization", "@name"): 9}
VECTORS = {"lb": "-5d0,-1,0,1", "ub": "1,2,3,4", "cl": "-inf,-1,0", "cu": "1,2,3"}

# Below DBL_MIN and rounded UP to it: glibc's strtod returns DBL_MIN and says
# ERANGE (C/logs/glibc_strtod_erange.log), so the XML text is ERROR[44] -- and
# float() reads DBL_MIN without a word, which a generator testing the value
# would write as a number the parser accepts.
ROUNDS_TO_DBL_MIN = "2.2250738585072012e-308"
# hpcopt_num_parse copies the text into char buf[128] and refuses a text that
# does not fit: 128 characters is one too many.
TOO_LONG = "0." + "1" * 126
# ...and 127 characters is the longest number text the XML route reads, which
# a JSON number literal has to reach as well (cJSON copied 63).
LONGEST = "0." + "1" * 125


def empty_rc(section, name, ftype):
    """a field left EMPTY: ERROR[44] for a number, since "" is not one; ERROR[37]
    for a vector, which then has no values; for a name, what the parser does
    with the empty string -- a family, a deletion scheme and both solver slots
    take it (the empty solver is "none"), the two @name attributes refuse it,
    and so does local_solvers, which must name two solvers"""
    if ftype in ("int", "num"):
        return 44
    if ftype == "vec":
        return 37
    if ftype == "pair":
        return 13
    return {("method", "@name"): 12, ("parallelization", "@name"): 9}.get((section, name), 0)


def default_rc(section, name, ftype):
    """the literal "default": 0 where the parser maps it to the absent sentinel,
    the field's own refusal everywhere else"""
    if F.accepts_default(section, name):
        return 0
    return {("method.local_options", "solver"): 13,
            ("method.local_options", "local_solvers"): 13,
            ("method", "@name"): 12, ("parallelization", "@name"): 9,
            ("run", "typebench"): 0}.get((section, name), 44)


def check_table(build):
    """ABSENT_RC against the table's `required` column, both ways."""
    bad = []
    for section, fields in F.FIELDS.items():
        for name, _t, req, _e, _n in fields:
            if (section, name) in CONDITIONAL:
                continue
            if build == "seq" and (section == "parallelization" or name == "parallelization"):
                continue
            required = req is True or req in ("either", "mpi")
            if required != ((section, name) in ABSENT_RC):
                bad.append("%s %s: required=%r, ABSENT_RC %s" % (
                    section or "(document)", name, req,
                    "lists it" if not required else "does not list it"))
    return bad


def leaf_cases(section, name, ftype, enum, build):
    """the mutations of one non-section field"""
    key = dump_key(F, section, name)
    elem = name[1:] if name.startswith("@") else name
    ctx = CONTEXT.get((section, name), [])
    cases = []

    def add(kind, label, value, **kw):
        cases.append(Case(kind, "%s %s" % (key, label), ctx + [(section, name, value)], **kw))

    add("absent", "absent", ABSENT, rc=ABSENT_RC.get((section, name), 0))
    add("empty", "empty", T(""), rc=empty_rc(section, name, ftype),
        needle="<%s> is not a number" % elem if ftype in ("int", "num") else None)
    add("default", '"default"', T("default"), rc=default_rc(section, name, ftype))
    if ftype == "int":
        v = VALID_INT.get(name, "7")
        add("valid", "text %r" % v, T(v), line="%s=%d" % (key, int(v)))
        add("spelling", "number", V(v.lstrip("+"), int(v)), line="%s=%d" % (key, int(v)))
        if name in FLAG_INTS:
            add("spelling", "true", V("1", True), line="%s=1" % key)
        add("invalid", 'text "2.5"', T("2.5"), rc=44, needle="<%s> is not a number" % elem)
        # strtol reads 7 and leaves ".0": refused, where the JSON number 7.0 is
        # the double 7, written "7" -- the generator has to keep the text
        add("invalid", 'text "7.0"', T("7.0"), rc=44, needle="<%s> is not a number" % elem)
    elif ftype == "num":
        add("valid", 'text "5d0"', T("5d0"), line="%s=5" % key)
        add("spelling", "number 2.5", V("2.5", 2.5), line="%s=2.5" % key)
        add("invalid", 'text "abc"', T("abc"), rc=44, needle="<%s> is not a number" % elem)
        add("invalid", 'text "inf"', T("inf"), rc=44, needle="<%s> is not a number" % elem)
        add("invalid", "text %s" % ROUNDS_TO_DBL_MIN, T(ROUNDS_TO_DBL_MIN), rc=44,
            needle="<%s> is not a number" % elem)
        add("invalid", "a text of %d characters" % len(TOO_LONG), T(TOO_LONG), rc=44,
            needle="<%s> is not a number" % elem)
    elif ftype == "vec":
        text = VECTORS[name]
        n = len(text.split(","))
        add("valid", "text %r" % text, T(text))
        native = [-5, -1.5, -0.0, 1][:n] if name in ("lb", "cl") else [1, 2.5, 3, 4][:n]
        add("spelling", "array", V(",".join(gen_text(x) for x in native), native))
        add("spelling", "array of strings", V(text, text.split(",")))
        add("invalid", "an item that is not a number",
            T(",".join(["1", "abc"] + ["1"] * (n - 2))), rc=44,
            needle="<%s> is not a number" % elem)
        add("invalid", "one value short", T(",".join(["1"] * (n - 1))), rc=37)
        add("invalid", "an item %s" % ROUNDS_TO_DBL_MIN,
            T(",".join([ROUNDS_TO_DBL_MIN] + ["1"] * (n - 1))), rc=44,
            needle="<%s> is not a number" % elem)
        add("json-only", "a boolean among the values", V(None, [1, True] + [1] * (n - 2)),
            rc=1, needle="problem.%s[1]: unsupported item" % name, json_only=True)
        add("json-only", "an array of arrays", V(None, [[1] * n, [2] * n]), rc=1,
            needle="problem.%s: an array of arrays or of objects" % name, json_only=True)
    elif ftype == "str":
        alt = VALID_STR.get((section, name))
        if (section, name) == ("method", "@name"):
            alt = "coshade" if build == "mpi" else "shade"
        add("valid", "text %r" % alt, T(alt), line="%s=%s" % (key, alt))
        add("invalid", 'name "nosuch"', T("nosuch"), rc=INVALID_STR_RC[(section, name)])
        if not name.startswith("@"):
            add("valid", "with blanks around", T("  %s  " % alt), line="%s=%s" % (key, alt))
    elif ftype == "pair":
        add("valid", "text", T("dhc, nlopt.SBPLX"), line="%s=dhc,nlopt.SBPLX" % key)
        add("spelling", "array", V("dhc,nlopt.SBPLX", ["dhc", "nlopt.SBPLX"]),
            line="%s=dhc,nlopt.SBPLX" % key)
        add("invalid", "three names", T("dhc, nlopt.SBPLX, cmaes"), rc=13,
            needle="must name exactly two solvers")
        cases.append(Case("invalid", "%s with a non-empty solver" % key,
                          [(section, name, T("dhc, nlopt.SBPLX"))], rc=13,
                          needle="<local_solvers> and a non-empty <solver>"))
    return cases


def gen_text(x):
    """the text json_input.c writes for a JSON number (gen_json_inputs mirrors it)"""
    import gen_json_inputs
    return gen_json_inputs._c_number_text(float(x))


def point_cases():
    """<point>, whose two keys (@fx, x) are mutated together with the element:
    (label, XML points [(fx or None, text)], JSON value, expectations)"""
    table = [
        ("absent", ABSENT, ABSENT, dict(rc=0, line="problem.number_init_sol=0")),
        ("one point, the XML string", [(None, "1,1,1,1")], "1,1,1,1", dict(rc=0, line="problem.point[000]=1,1,1,1")),
        ("one point, an array", [(None, "1,1,1,1")], [1, 1, 1, 1], dict(rc=0, line="problem.point[000]=1,1,1,1")),
        ("one point, an object", [("2.5", "1,1,1,1")], {"@fx": 2.5, "x": [1, 1, 1, 1]}, dict(rc=0, line="problem.point[000].fx=2.5")),
        ("two points, arrays", [(None, "1,1,1,1"), (None, "2,2,2,2")], [[1, 1, 1, 1], [2, 2, 2, 2]], dict(rc=0, line="problem.number_init_sol=2")),
        ("two points, object then array", [("1", "1,1,1,1"), (None, "2,2,2,2")], [{"@fx": 1, "x": [1, 1, 1, 1]}, [2, 2, 2, 2]], dict(rc=0, line="problem.point[001]=2,2,2,2")),
        ("Fortran exponents", [(None, "1d0,2D0,3,4")], ["1d0", "2D0", 3, 4], dict(rc=0, line="problem.point[000]=1,2,3,4")),
        ("one value short", [(None, "1,1,1")], [1, 1, 1], dict(rc=37, needle="<point> number 1 has 3 values")),
        ("empty", [(None, "")], "", dict(rc=37, needle="<point> number 1 has 0 values")),
        ("fx and no coordinates", [("1", "")], {"@fx": 1}, dict(rc=37, needle="<point> number 1 has 0 values")),
        ("fx not a number", [("abc", "1,1,1,1")], {"@fx": "abc", "x": [1, 1, 1, 1]}, dict(rc=44, needle="<point fx> is not a number")),
        ("fx infinite", [("inf", "1,1,1,1")], {"@fx": "inf", "x": [1, 1, 1, 1]}, dict(rc=44, needle="<point fx> is not a number")),
        ("fx empty", [("", "1,1,1,1")], {"@fx": "", "x": [1, 1, 1, 1]}, dict(rc=44, needle="<point fx> is not a number")),
        ("a coordinate infinite", [(None, "inf,1,1,1")], ["inf", 1, 1, 1], dict(rc=44, needle="<point> is not a number")),
        ("a coordinate " + ROUNDS_TO_DBL_MIN, [(None, ROUNDS_TO_DBL_MIN + ",1,1,1")], [ROUNDS_TO_DBL_MIN, 1, 1, 1], dict(rc=44, needle="<point> is not a number")),
        ("fx " + ROUNDS_TO_DBL_MIN, [(ROUNDS_TO_DBL_MIN, "1,1,1,1")], {"@fx": ROUNDS_TO_DBL_MIN, "x": [1, 1, 1, 1]}, dict(rc=44, needle="<point fx> is not a number")),
        ("a coordinate of %d characters" % len(TOO_LONG), [(None, TOO_LONG + ",1,1,1")], [TOO_LONG, 1, 1, 1], dict(rc=44, needle="<point> is not a number")),
    ]
    out = [Case("point", "problem.point " + label, [("problem", "point", ABSENT if xml is ABSENT else V(xml, js))], **kw)
           for label, xml, js, kw in table]
    json_only = [
        ("x an array of arrays", {"x": [[1, 1, 1, 1]]}, "problem.point.x: an array of arrays or of objects"),
        ("a boolean coordinate", [1, True, 1, 1], "problem.point[1]: unsupported item"),
        ("a coordinate past the double range", Raw("[1e400, 1, 1, 1]"), "problem.point[0]: number outside the range of a double"),
        ("fx twice", Raw('{"@fx": 1, "@fx": 2, "x": [1, 1, 1, 1]}'), 'duplicate key "problem.point.@fx"'),
    ]
    out += [Case("json-only", "problem.point " + label, [("problem", "point", V(None, js))],
                 rc=1, needle=needle, json_only=True) for label, js, needle in json_only]
    return out


def section_cases(build):
    out = []
    for parent, fields in F.FIELDS.items():
        for name, ftype, _req, _e, _n in fields:
            if ftype != "section" or (build == "seq" and name == "parallelization"):
                continue
            path = parent + "." + name if parent else name
            out.append(Case("section", "%s absent" % path, [(parent, name, ABSENT)],
                            rc=ABSENT_RC.get((parent, name), 0)))
            out.append(Case("section", "%s empty" % path, [(parent, name, {})],
                            rc=EMPTY_SECTION_RC.get((parent, name), 0)))
    out.append(Case("section", "local_options absent says n1=-2", [("method", "local_options", ABSENT)],
                    rc=0, line="local_options.n1=-2"))
    out.append(Case("section", "local_options empty says n1=-1", [("method", "local_options", {})],
                    rc=0, line="local_options.n1=-1"))
    return out


def spelling_cases():
    """JSON-only shapes: the ones with an XML twin must equal it, the others
    must be refused naming their path."""
    pairs = [
        ('a number as {"x": ...}', [("run.stopping_criteria", "n_run", V("7", {"x": 7}))], "stopping_criteria.n_run=7"),
        ("a whole float in an integer field", [("run.stopping_criteria", "n_run", V("7", 7.0))], "stopping_criteria.n_run=7"),
        ("false in a 0/1 field", [("run", "logfile", V("0", False))], "run.logfile=0"),
        ("a negative zero", [("run.stopping_criteria", "vtr", V("-0", -0.0))], "stopping_criteria.vtr=-0"),
        ("a decimal", [("method.global_options", "tolf", V("0.1", 0.1))], "global_options.tolf=0.10000000000000001"),
        ("seventeen digits", [("method.local_options", "balance", V("0.12345678901234568", 0.12345678901234568))], "local_options.balance=0.12345678901234568"),
        ("a whole number from 1e15 up", [("run.stopping_criteria", "maxevaluation", V("1e+15", 1e15))], "stopping_criteria.maxevaluation=1000000000000000"),
        ("an empty array as a vector", [("problem", "lb", V("", []))], None),
        ("an integer past int32", [("run", "id", V("3000000000", 3000000000))], None),
        ("an unknown key", [("run", "maxTime", T("5"))], None),
    ]
    out = [Case("spelling", label, edits, line=line) for label, edits, line in pairs]
    out.append(Case("spelling", "a number literal of %d characters" % len(LONGEST),
                    [("run.stopping_criteria", "vtr", V(LONGEST, Raw(LONGEST)))], rc=0))
    # an unknown key is warned about and ignored on both routes, whatever it
    # holds -- the JSON route used to judge its content as if it were a field
    for label, xml, js in (("a number past the double range", "1e400", Raw("1e400")),
                           ("null", "", None)):
        out.append(Case("spelling", "an unknown key holding " + label,
                        [("run", "foo", V(xml, js))], rc=0, same_as_base=True))
    out.append(Case("spelling", "comments everywhere",
                    [("", "_comment", V(OMIT, "at the root")), ("run", "_n", V(OMIT, 7)),
                     ("method.local_options", "_why", V(OMIT, {"a": [[1, 2]], "b": None}))],
                    rc=0, same_as_base=True))
    refusals = [
        ("null in a field", [("run", "verbose", V(None, None))], "run.verbose: unsupported value"),
        ("null as a block", [("method", "user_options", V(None, None))], "method.user_options: unsupported value"),
        ("a key twice", [("run", "verbose", V(None, Raw('"0", "verbose": "1"')))], 'duplicate key "run.verbose"'),
        ("a block as an array of objects", [("method", "local_options", V(None, [{"solver": "dhc"}]))], "method.local_options: an array of arrays or of objects"),
        ("an object among the values", [("problem", "ub", V(None, [10, {"x": 1}, 10, 10]))], "problem.ub[1]: unsupported item"),
        ("a number past the double range", [("run.stopping_criteria", "maxtime", V(None, Raw("1e400")))], "run.stopping_criteria.maxtime: number outside the range of a double"),
        ("a bound past the double range", [("problem", "cu", V(None, Raw("[1e400, 10, 5]")))], "problem.cu[0]: number outside the range of a double"),
        # below the smallest normal double: strtod says ERANGE, the XML route
        # refuses the same literals with ERROR[44] (both 1r v_underflow_xml and
        # the parser's hpcopt_num_parse), and this route used to read 0 / a denormal
        ("a number below the double range", [("run.stopping_criteria", "maxtime", V(None, Raw("1e-400")))], "run.stopping_criteria.maxtime: number outside the range of a double"),
        ("a subnormal bound", [("problem", "lb", V(None, Raw("[1e-310, 0, 0, 0]")))], "problem.lb[0]: number outside the range of a double"),
        ("a control character", [("run", "typebench", V(None, "custom\x01ized"))], "run.typebench: control character 0x01"),
        ("a key that cannot be an element name", [("run", "max time", V(None, "5"))], '"max time" cannot be an XML element name'),
    ]
    out += [Case("json-only", label, edits, rc=1, needle=needle, json_only=True)
            for label, edits, needle in refusals]
    # what no XML can write, inside a key the grammar does not have: warned,
    # ignored, and the run is the base input's -- the refusals above are for
    # what the parser would read
    ignored = [
        ("a key twice", [("run", "foo", V(None, Raw('{"a": 1, "a": 2}')))], "run"),
        ("an array of arrays", [("run", "foo", V(None, [[1, 2], [3, 4]]))], "run"),
        ("a control character", [("run", "foo", V(None, "a\x01b"))], "run"),
        ("a key no element can have", [("run", "foo", V(None, {"a b": 1}))], "run"),
        ("null, in a point object", [("problem", "point",
                                      V(None, [{"@fx": "-40.9575", "x": "3,4,5,1", "foo": None},
                                               {"x": "1,2,3,4"}]))], "problem.point"),
    ]
    out += [Case("json-only", "an unknown key holding " + label, edits, rc=0,
                 needle='WARNING: unknown key "foo" in "%s" ignored' % where,
                 json_only=True, same_as_base=True)
            for label, edits, where in ignored]
    return out


def all_cases(build):
    cases = []
    for section, fields in F.FIELDS.items():
        if build == "seq" and section == "parallelization":
            continue
        for name, ftype, _req, enum, _n in fields:
            if ftype not in ("section", "points"):
                cases += leaf_cases(section, name, ftype, enum, build)
    return cases + point_cases() + section_cases(build) + spelling_cases()


def run(case, base, work, base_out):
    doc = apply(base, case.edits)
    jpath = os.path.join(work, "m.json")
    with open(jpath, "w") as f:
        f.write(to_json(doc))
    rcj, outj, errj = H.dump(BIN, jpath)
    if case.json_only:
        alltext = H.text(outj + errj)
        why = []
        if rcj != case.rc:
            why.append("JSON exited %d, expected %d" % (rcj, case.rc))
        if case.needle and case.needle not in alltext:
            why.append("the message does not name %r" % case.needle)
        if case.same_as_base and outj != base_out:
            why.append("the dump is not the base input's")
        return why, alltext
    xpath = os.path.join(work, "m.xml")
    with open(xpath, "w") as f:
        f.write(to_xml(doc))
    rcx, outx, errx = H.dump(BIN, xpath)
    alltext = H.text(outx + errx)
    why = []
    if rcx != rcj:
        why.append("exit codes differ: xml %d, json %d" % (rcx, rcj))
    if outx != outj:
        why.append("stdout differs:\n" + H.first_differences(outx, outj))
    sx, sj = H.stderr_signature(errx), H.stderr_signature(errj)
    if sx != sj:
        why.append("stderr differs: xml %r, json %r" % (sx[:3], sj[:3]))
    if case.rc is not None and rcx != case.rc:
        why.append("exit %d where the table says %d" % (rcx, case.rc))
    if case.needle and case.needle not in alltext:
        why.append("the message does not name %r" % case.needle)
    # a case that names a dump line says the input parses: an exit code other
    # than 0 is a failure, not a reason to skip the line
    if case.line and rcx != 0:
        why.append("a dump line was expected (%s) and the XML route exited %d"
                   % (case.line, rcx))
    elif case.line and case.line not in H.text(outx).splitlines():
        why.append("the dump has no line %s" % case.line)
    if case.same_as_base and outx != base_out:
        why.append("the dump is not the base input's")
    why += generated_twin(xpath, work, rcx, outx, sx)
    return why, alltext


def generated_twin(xpath, work, rcx, outx, sx):
    """the third route: the XML through tools/gen_json_inputs.py, against the
    XML route's exit code, stdout and stderr signature"""
    try:
        twin = gen.dumps(gen.build(xpath))
    except (ET.ParseError, ValueError) as exc:
        return ["the generator cannot convert the XML: %s" % exc]
    gpath = os.path.join(work, "g.json")
    with open(gpath, "w") as f:
        f.write(twin)
    rcg, outg, errg = H.dump(BIN, gpath)
    why = []
    if rcg != rcx:
        why.append("generated twin: exit %d, the XML %d" % (rcg, rcx))
    if outg != outx:
        why.append("generated twin: stdout differs:\n" + H.first_differences(outx, outg))
    sg = H.stderr_signature(errg)
    if sg != sx:
        why.append("generated twin: stderr differs: xml %r, twin %r" % (sx[:3], sg[:3]))
    return why


def main():
    os.chdir(ROOT)
    if not os.access(BIN, os.X_OK):
        print("SKIP: %s not built" % BIN)
        return 0
    work = tempfile.mkdtemp(prefix="input_matrix_")
    try:
        probe = os.path.join(work, "probe.xml")
        with open(probe, "w") as f:
            f.write(to_xml(base_doc("mpi")))
        rc, _, _ = H.dump(BIN, probe)
        if rc == 127:
            print("SKIP: rc=127, the binary could not be loaded (missing library)")
            return 0
        build = H.detect_build(BIN, probe)
        base = base_doc(build)
        bad = check_table(build)
        for line in bad:
            print("FAIL: the matrix and tools/input_fields.py disagree: %s" % line)
        # the base itself, first: everything below is a difference from it
        b = Case("base", "the base input", [], rc=0)
        why, alltext = run(b, base, work, None)
        if why:
            print("FAIL: the base input: %s" % "; ".join(why))
            return 1
        _, base_out, _ = H.dump(BIN, os.path.join(work, "m.xml"))
        cases = all_cases(build)
        failed, kinds = 0, {}
        for c in cases:
            why, alltext = run(c, base, work, base_out)
            kinds.setdefault(c.kind, [0, 0])[0] += 1
            if why:
                failed += 1
                kinds[c.kind][1] += 1
                print("FAIL: %s [%s]" % (c.label, c.kind))
                for w in why:
                    for line in w.splitlines()[:8]:
                        print("      %s" % line)
                for line in alltext.splitlines()[:4]:
                    print("      | %s" % line)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    for kind in sorted(kinds):
        print("  %-10s %4d cases, %d failed" % (kind, kinds[kind][0], kinds[kind][1]))
    pairs = sum(1 for c in cases if not c.json_only)
    print("MATRIX (%s build): %d cases (%d XML/JSON pairs, %d JSON-only), %d failed"
          % (build, len(cases), pairs, len(cases) - pairs, failed))
    if failed or bad:
        print("FAIL: field-mutation matrix")
        return 1
    print("PASS: field-mutation matrix")
    return 0


if __name__ == "__main__":
    sys.exit(main())
