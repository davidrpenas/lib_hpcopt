#!/usr/bin/env python3
"""Generate a JSON input from an XML input, field for field.

The JSON front end (src/input_module/json_input.c) has no parser of its own: it
turns the JSON back into an XML document and hands that to the same
field-mapping code the .xml path uses. So a correct generator is one whose
output, put back through that conversion, yields the SAME document -- and
validation/test_input_parity.py checks exactly that, over every shipped input,
by diffing the two --dump-config dumps.

The mapping, which is json_input.c's read backwards:

  element with children      -> object, one key per child tag
  element repeated among its siblings (<point>) -> an ARRAY, one item per
                                occurrence; json_input.c repeats an element only
                                when the items are arrays or objects, so an item
                                that is a bare scalar is wrapped as {"x": ...}
  attribute (name=, fx=)     -> "@name" / "@fx" on the element's own object
  element with attributes
    AND a value (<point fx>) -> object whose "x" holds the value: "x" is the
                                reserved text key
  lb/ub/cl/cu/point text     -> an ARRAY of the comma-separated items, which is
                                what json_input.c comma-joins back
  a NAME field (typebench, solver, finish, delete, local_solvers, @name) -> its
                                text, never a number ("007" stays "007")
  text directly inside a block -> left out, with a note: the parser never reads it
  anything else              -> the leaf value

WHEN A LEXEME STAYS A STRING. A number is emitted as a JSON number only when
the C reader of the field reads the text json_input.c will write for it exactly
as it reads the original text -- accepted with the same value, or refused both
times. The reader depends on the FIELD'S TYPE (tools/input_fields.py), which
scalar() is given:

  * an integer field (hpcopt_int_field) reads with strtol and REFUSES what
    strtol leaves behind. So only a plain integer lexeme becomes a number
    there: "7.0" and "7e0" are ERROR[44] in the XML, while the JSON numbers
    7.0 and 7e0 are the double 7, which json_input.c writes "7" and the parser
    accepts. strtol reads 7 out of all three texts; only the type tells them
    apart;
  * a double field, a bound and a coordinate (hpcopt_num_parse) read with
    strtod, which %.17g -- the round-trip width of binary64 -- always
    satisfies, and refuse three things the value cannot show: a text below the
    range of a double, which strtod rounds and flags with ERANGE (the test is
    made on the TEXT, because "2.2250738585072012e-308" rounds up to DBL_MIN
    and float() says nothing), a text past it, and a text of 128 characters or
    more, which does not fit the parser's buffer -- kept exactly as written,
    blanks included, so the refusal is the XML's;
  * everywhere, a lexeme strtol would read differently from C's rendering of
    its value ("1e10": 1 to strtol, "10000000000" once rendered) stays text,
    which keeps the author's spelling of an exponent.

Everything the tests cannot make that promise for is kept verbatim as a JSON
string, which json_input.c copies into the element byte for byte: the Fortran
exponents ("-5d0"), the infinities in <cl> ("-inf"), the exponent lexemes
("1e10"), the keywords ("default", "dhc"), the empty element, a negative zero
("-0", which Python's json writes as the integer 0), a literal outside the range
of a double ("1e-400", "1e-310": json_input.c refuses such a JSON number, the
loader refuses the text with ERROR[44] as it refuses the XML) and a whole number
from 1e15 up ("1e15", "-1e24", written "1e+15" by json_input.c and
1000000000000000.0 by Python's json). The test mirrors sb_put_num exactly
(_c_number_text), so it is the text C actually writes that is checked.

A text kept because the parser refuses it is kept without the blanks around it
(except a text too long for the buffer, above), so the ERROR[44] it gets quotes
the value without them; the exit code is the XML's.
"""
import json
import math
import re
import os
import sys
from decimal import Decimal
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import input_fields  # noqa: E402  (tools/, this file's directory)
import tree_components as TC  # noqa: E402  (tools/, likewise)

# The elements whose text is a comma-separated vector. Only these are split:
# a comma inside any other element is part of its text.
VECTOR_TAGS = ("lb", "ub", "cl", "cu", "point")


def _field_types():
    """{(section path, key): type} for every field of the grammar and the keys
    of a <point> object, from the table the schema and the C whitelist are
    generated from (tools/input_fields.py)."""
    types = {}
    for section, fields in input_fields.FIELDS.items():
        for name, ftype, _req, _enum, _notes in fields:
            types[(section, name)] = ftype
    for name, ftype, _req, _enum, _notes in input_fields.POINT_OBJECT_KEYS:
        types[("problem.point", name)] = ftype
    return types


FIELD_TYPES = _field_types()

# Fields whose value is a NAME to the parser -- compared with strcmp after
# removeSpace (typebench, solver, finish, delete) or split on commas and
# strip_blanks'd (local_solvers) -- and never read as a number. scalar() made a
# JSON number of anything that looked like one, so <typebench> 007 had the twin
# "typebench": 7, which is a different family.
TEXT_TYPES = ("str", "pair")

# The reserved key that carries an element's text when the element is written
# as an object because it also has attributes (JSON_TEXT_KEY in json_input.c).
TEXT_KEY = "x"

# What C's strtod reads as a number and Python's float() reads the same way.
# Deliberately narrower than float(): no "inf", no "nan", no "1_0" (a Python
# literal that strtod stops at the underscore of), no "0d0".
NUMBER = re.compile(r'^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$')

INT_PREFIX = re.compile(r'^[+-]?\d+')

# The blanks the C readers skip around a value: strtol and strtod skip every
# isspace() character before it (C locale), hpcopt_int_field and
# hpcopt_num_parse only these four after it. str.strip() takes more -- \v and \f
# at the end, every Unicode blank -- and would make a number of a text C refuses.
C_LEADING = " \t\n\v\f\r"
C_TRAILING = " \t\n\r"

# hpcopt_num_parse copies the element text into char buf[128] and refuses a
# text that does not fit, blanks included. hpcopt_int_field has no such limit.
NUM_TEXT_MAX = 128

# 2**-1022, the smallest normal double, exactly (Decimal of a float is exact).
DBL_MIN = Decimal(sys.float_info.min)


def _c_number_text(v):
    """The text json_input.c's sb_put_num() writes for this (finite) double:
    "-0" for a negative zero, an integer when whole and below 1e15, otherwise
    the shortest of %.15g/%.16g/%.17g that reads back as the same double."""
    if v == 0 and math.copysign(1.0, v) < 0:
        return "-0"
    if -1e15 < v < 1e15 and v == int(v):
        return "%d" % int(v)
    for prec in (15, 16):
        t = "%.*g" % (prec, v)
        if float(t) == v:
            return t
    return "%.17g" % v


def _below_double_range(t):
    """The lexeme's exact value is not zero and below DBL_MIN in magnitude.
    strtod rounds such a text to zero, to a subnormal or up to DBL_MIN itself,
    and flags it with ERANGE (C/logs/glibc_strtod_erange.log): json_input.c
    refuses such a JSON number and the loader refuses the text with ERROR[44],
    so the twin keeps the text -- and with it the refusal the XML gets. Decided
    on the TEXT: float("2.2250738585072012e-308") is DBL_MIN, and a test on the
    value let it through as a number the parser accepts.

    The bound is deliberately DBL_MIN and not the exact ERANGE threshold. glibc
    on x86-64 detects underflow after rounding, so a text in the half ulp below
    DBL_MIN that rounds up to it ("2.2250738585072013e-308") is not flagged,
    while a libc that detects it before rounding flags it. Keeping that sliver
    as text is exact on both, because json_input.c hands the text to the same
    strtod the XML route calls."""
    d = Decimal(t).copy_abs()          # copy_abs: exact, no context rounding
    return d != 0 and d < DBL_MIN


def _strtol(t):
    """What C's strtol(t, NULL, 10) reads: the leading integer, or 0."""
    m = INT_PREFIX.match(t)
    return int(m.group(0)) if m else 0


def scalar(token, ftype=None):
    """One lexeme of a field of type `ftype` ("int", "num", "vec", "points";
    None for a key outside the grammar) -> a JSON number when the round trip
    through json_input.c is exact, else the text."""
    if ftype != "int" and len(token) >= NUM_TEXT_MAX:
        return token                   # too long for hpcopt_num_parse: as written
    t = token.lstrip(C_LEADING).rstrip(C_TRAILING)
    if not NUMBER.match(t):
        return t
    if ftype == "int" and not INT_PREFIX.fullmatch(t):
        return t                       # "7.0", "7e0": strtol leaves junk, ERROR[44]
    v = float(t)
    if v != v or v in (float("inf"), float("-inf")):
        return t                       # 1e400 and friends
    if v == 0 and math.copysign(1.0, v) < 0:
        return t                       # -0: Python's json writes the integer 0
    if _below_double_range(t):
        return t                       # 1e-400, 1e-310: ERANGE on both routes
    if abs(v) >= 1e15 and v == int(v):
        # json_input.c writes a whole number from 1e15 up in exponent form
        # ("1e+15") and Python's json in fixed form with a ".0"; neither is what
        # the author wrote, and an integer field refuses both quoting a text the
        # XML route never shows. The lexeme itself is exact everywhere.
        return t
    back = _c_number_text(v)
    if float(back) != v:               # %.17g must name the double exactly
        return t
    if _strtol(back) != _strtol(t):    # ... and strtol must agree with itself
        return t
    if INT_PREFIX.fullmatch(t):
        i = int(t)
        # beyond 2**53 a JSON number is no longer the integer that was written
        return i if abs(i) <= 2 ** 53 else t
    return v


def _path(parent, tag):
    return parent + "." + tag if parent else tag


def _text_value(el, ftype):
    raw = el.text or ""
    if ftype in TEXT_TYPES:
        # removeSpace drops every SPACE of these values and nothing else, so
        # stripping spaces -- and only spaces -- keeps the twin exact
        return raw.strip(" ")
    # each item as the parser's strtok hands it over, blanks included: the
    # length the parser refuses is the item's (scalar() strips the rest)
    if el.tag in VECTOR_TAGS and "," in raw:
        return [scalar(part, ftype) for part in raw.split(",")]
    return scalar(raw, ftype)


def _repeatable(v):
    """json_input.c repeats an element once per item only when the items are
    arrays or objects; a scalar item would be one more value of one vector."""
    return v if isinstance(v, (list, dict)) else {TEXT_KEY: v}


def conv(el, parent="", notes=None):
    """One element -> its JSON value. `parent` is the dotted path of the
    enclosing element ("" for the document): with the tag it names the field of
    the grammar, and so its type. `notes` collects what the twin leaves out."""
    path = _path(parent, el.tag)
    kids = list(el)
    obj = {}
    for k, v in el.attrib.items():
        key = "@" + k
        # xmlGetProp hands the parser the attribute exactly as written, so a
        # text attribute (a method or parallelization name) is copied verbatim;
        # fx is a number like any other
        ftype = FIELD_TYPES.get((path, key))
        obj[key] = v if ftype in TEXT_TYPES else scalar(v, ftype)
    if kids:
        stray = (el.text or "").strip()
        if stray and notes is not None:
            # The parser reads the ELEMENTS of a block and never its text, so
            # this text means nothing in the XML: the three circadian inputs
            # carry a ">" left after a comment ("-->>") inside <local_options>.
            # Written as "x" it became a key the JSON route warned about on
            # every run -- an output the XML never produced.
            notes.append("%s: text %r directly inside the block left out: the "
                         "parser reads only its elements" % (path, stray))
        obj.update(conv_children(kids, path, notes))
        return obj
    value = _text_value(el, FIELD_TYPES.get((parent, el.tag)))
    if not obj:
        return value                       # a plain leaf
    obj[TEXT_KEY] = value                  # <point fx="..."> 1,2,3 </point>
    return obj


def conv_children(kids, parent="", notes=None):
    """Children of one element, grouped by tag. A tag that occurs more than once
    becomes an array that repeats the element -- which the grammar allows for
    <point> and nothing else: json_input.c refuses any other repeating array,
    and the XML loader would have read one of the copies (the last leaf, the
    first block) without a word."""
    order, buckets = [], {}
    for k in kids:
        if k.tag not in buckets:
            buckets[k.tag] = []
            order.append(k.tag)
        buckets[k.tag].append(k)
    out = {}
    for tag in order:
        group = buckets[tag]
        if len(group) == 1:
            out[tag] = conv(group[0], parent, notes)
        elif FIELD_TYPES.get((parent, tag)) == "points":
            out[tag] = [_repeatable(conv(e, parent, notes)) for e in group]
        else:
            raise ValueError("<%s> appears %d times in <%s>: only <point> may repeat, "
                             "and the parser would read one of the copies"
                             % (tag, len(group), parent or "xml"))
    return out


def build(src, notes=None):
    """The JSON twin of an XML input, as a dict. `notes`, when a list, receives
    one line per thing the twin leaves out on purpose."""
    return conv_children(list(ET.parse(src).getroot()), "", notes)


def dumps(doc):
    """The exact bytes every generated JSON input is written with. allow_nan:
    Python's json writes NaN and Infinity, which are not JSON -- cJSON refuses
    a file holding one as a parse error -- so a document carrying one is a
    ValueError here instead of a file that does not load."""
    return json.dumps(doc, indent=2, allow_nan=False) + "\n"


# The twins this generator owns: one next to every shipped XML, same basename.
# inputs/nist/ and inputs/nist_suite.* are written by tools/gen_nist_inputs.py,
# both formats from one table, and stay its own.
NIST_OWNED = ("inputs/nist/", "inputs/nist_suite.xml")

# The five named examples in inputs/json/, each an EXACT twin of its source,
# byte for byte the file next to that source. BBOB.json and BBOBnoiseless.json
# used to be built with n_run forced to 1 -- the campaign's setting, written
# into the examples -- so BBOB.json said n_run 1 where its XML says 10;
# tools/gen_campaign_json.py applies that setting now, where it belongs.
NAMED = [
    ("inputs/Python_P1.xml",              "inputs/json/VEP.json"),
    ("inputs/PEtab_PL_v3_0_0_SACESS.xml", "inputs/json/PLANG.json"),
    ("inputs/campaign/B6_sacess.xml",     "inputs/json/AMIGO.json"),
    ("inputs/bbob_noise_sacess.xml",      "inputs/json/BBOB.json"),
    ("inputs/bbob_noiseless_sacess.xml",  "inputs/json/BBOBnoiseless.json"),
]


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def shipped_xml(root=ROOT):
    """Every shipped XML input whose twin this generator writes, repo-relative
    and sorted. Hidden directories (inputs/.bak_*) are working copies."""
    found = []
    for dirpath, dirnames, filenames in os.walk(os.path.join(root, "inputs")):
        dirnames[:] = sorted(d for d in dirnames if not d.startswith("."))
        for fn in sorted(filenames):
            rel = os.path.relpath(os.path.join(dirpath, fn), root).replace(os.sep, "/")
            if fn.endswith(".xml") and not rel.startswith(NIST_OWNED):
                found.append(rel)
    return sorted(found)


def named():
    """NAMED, without the PLANG example when the PLANG run configurations are
    not in the tree (tools/tree_components.py), and the pairs left out."""
    if TC.plang_present(ROOT):
        return list(NAMED), []
    return ([(s, d) for s, d in NAMED if not TC.is_plang(s)],
            [(s, d) for s, d in NAMED if TC.is_plang(s)])


def artefacts():
    """[(path relative to the repo root, exact text)] for every file this
    generator owns: the twin of each shipped XML, then the named examples."""
    out = []
    for src in shipped_xml():
        out.append((twin_path(src), dumps(build(os.path.join(ROOT, src)))))
    for src, dst in named()[0]:
        out.append((dst, dumps(build(os.path.join(ROOT, src)))))
    return out


USAGE = ("usage: gen_json_inputs.py [--check | --list]\n"
         "       gen_json_inputs.py convert <input.xml> [<output.json> | -]\n")


def twin_path(src):
    """inputs/AMIGO/X.xml -> inputs/AMIGO/X.json: a twin sits next to its XML."""
    base, ext = os.path.splitext(src)
    if ext.lower() != ".xml":
        raise ValueError("%s: not an .xml file" % src)
    return base + ".json"


def _over_an_xml(src, dst):
    """dst is the source itself, under any spelling of its path, or an .xml"""
    if dst.lower().endswith(".xml"):
        return True
    if os.path.realpath(dst) == os.path.realpath(src):
        return True
    return os.path.exists(dst) and os.path.exists(src) and os.path.samefile(src, dst)


def convert(args):
    """convert IN.xml [OUT.json | -]: the JSON twin of ANY XML input, written
    next to it unless OUT says otherwise ("-" is stdout). Notes go to stderr. An
    input this cannot express -- XML that does not parse, an element other than
    <point> written twice -- is exit 1 with the reason, and nothing is written.
    OUT may not be the source or any .xml: `convert X.xml X.xml` used to
    replace the input with its twin and exit 0 (exit 2 now, nothing written)."""
    if len(args) not in (1, 2):
        sys.stderr.write(USAGE)
        return 2
    src = args[0]
    if len(args) == 2 and args[1] != "-" and _over_an_xml(src, args[1]):
        sys.stderr.write("gen_json_inputs: %s: a twin is never written over an XML input "
                         "(the destination %s is the source or an .xml); give a .json path "
                         "or -\n" % (src, args[1]))
        return 2
    notes = []
    try:
        dst = args[1] if len(args) == 2 else twin_path(src)
        text = dumps(build(src, notes))
    except (ET.ParseError, ValueError, OSError) as exc:
        sys.stderr.write("gen_json_inputs: %s: %s\n" % (src, exc))
        return 1
    for n in notes:
        sys.stderr.write("gen_json_inputs: %s: note: %s\n" % (src, n))
    if dst == "-":
        sys.stdout.write(text)
    else:
        with open(dst, "w", encoding="utf-8") as f:
            f.write(text)
        print("wrote", dst)
    return 0


def main(argv=None):
    """Write every file this generator owns (the twin next to each shipped XML,
    and the named examples in inputs/json); with --check compare what would be
    written with what is on disk and write nothing (the statement
    tools/gen_nist_inputs.py --check makes for inputs/nist, so that a file
    edited by hand instead of through this generator cannot pass for a stale
    one, or the reverse); with --list print source -> file; with convert, turn
    one XML of the caller's into its twin."""
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv[:1] == ["convert"]:
        return convert(argv[1:])
    if argv not in ([], ["--check"], ["--list"]):
        sys.stderr.write(USAGE)
        return 2
    if argv == ["--list"]:
        for src in shipped_xml():
            print("%s -> %s" % (src, twin_path(src)))
        for src, dst in named()[0]:
            print("%s -> %s" % (src, dst))
        return 0
    check = argv == ["--check"]
    files = artefacts()
    bad = 0
    for src, dst in named()[1]:
        if not TC.skip(TC.PLANG, "%s -> %s not %s" % (src, dst, "checked" if check else "written")):
            bad += 1
    for dst, text in files:
        path = os.path.join(ROOT, dst)
        if check:
            try:
                with open(path, encoding="utf-8") as f:
                    on_disk = f.read()
            except IOError:
                print("MISSING:", dst); bad += 1; continue
            if on_disk != text:
                print("DIFFERS:", dst); bad += 1
        else:
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
    if check:
        print("gen_json_inputs --check: %d file(s) checked, %d differ" % (len(files), bad))
        return 1 if bad else 0
    print("gen_json_inputs: %d file(s) written" % len(files))
    return 0


if __name__ == "__main__":
    sys.exit(main())
