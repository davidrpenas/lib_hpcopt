#!/usr/bin/env python3
"""input_fields.py -- the whitelist of every field the input parser reads.

THE SINGLE SOURCE. The library accepts two input formats that must say the same
thing, and three different places need to agree on what "the same thing" is: the
JSON Schema that lints `inputs/json/*.json`, the C table that the parser uses to
tell an unknown key from a known one, and the prose in `docs/json_input.md`. They
used to be three hand-written lists, which is three chances to drift. Here the
list is written once, as data, and the other two are generated from it.

REGENERATE THE ARTEFACTS (both are checked in, and both must be regenerated in
the same commit as a change to the table below):

    python3 tools/input_fields.py --emit-schema > inputs/json/schema.json
    python3 tools/input_fields.py --emit-c      > include/input/input_fields.h

`--check` regenerates both in memory and compares them with the files on disk,
exiting non-zero when they disagree; `validation/test_json_schema.py` runs it so
that a table edited without regenerating is a red test and not a surprise later.

WHERE THE TABLE COMES FROM. Every entry below is a field some `extract_element_*`
in `src/input_module/input_module.c` actually reads, cross-checked against
`src/dump_config.c` (which prints exactly the fields the parser writes) and
against the element names used by `inputs/**/*.xml`. Three groups are deliberately
ABSENT, and each absence is a statement:

  * Element names DECLARED in input_module.c but never read -- `exptype`,
    `min_bench`, `max_bench`, `tolerance`, `repetitions`, `minDomain`,
    `maxDomain`, `output_temp`, `output_graph`, `init_point`, `gradient`. They
    are dead locals; writing one into an input has no effect, so the whitelist
    does not call them accepted.
  * Fields --dump-config prints that do NOT come from the input:
    `run.use_amigo` and `run.init_repetition` are assigned constants by the
    loader; `run.output_internal` is derived from detail_output/hdf5_output/json_output; the
    eight `parallelization.*` fields `migration_size`, `migration_freq_ite`,
    `max_time`, `commu`, `islandstrategy`, `topology`, `SelectionPolicy` and
    `ReplacePolicy` are only ZEROED by extract_element_parallelization and never
    read from the document. `inputs/AMIGO/TEMPLATE_BBOB_noise.xml` USED TO
    write a `<max_time>` that had never done anything; the element the parser
    reads is `<migration_max_time>` and the template says that now. It is the
    input that gave the unknown-element check built from this table its first
    real find.
  * `<maxtime>` at `run` level. It was read there and thrown away -- the read
    inside `<stopping_criteria>` assigns in both branches and always won -- and
    that dead read has since been removed. `maxtime` is a stopping criterion and
    appears once, under `run.stopping_criteria`.

THE SHAPE OF AN ENTRY is the 5-tuple (name, type, required, enum, notes):

  name      the key as the JSON writes it. A leading `@` means an XML ATTRIBUTE
            of the enclosing element, which json_input.c spells `"@name"`.
  type      one of:
              "section"  a nested object
              "int"      integer, parsed by hpcopt_int_field (strtol base 10:
                         `1e10` and `2.5` are ERROR[44] here, unlike "num")
              "num"      double, hpcopt_num_field -- Fortran `5d0` accepted,
                         infinity REFUSED, NaN refused
              "str"      free text
              "vec"      comma-separated doubles, hpcopt_num_bound, so an
                         infinite side (`-inf`) is legal
              "points"   the repeating <point> element: a vector with an
                         optional `fx` attribute. Its coordinates go through
                         hpcopt_num_FIELD, so unlike "vec" an infinity is
                         refused in them
              "pair"     exactly two names from the field's enum, as the
                         comma-separated string the XML writes (blanks around
                         the names are ignored, as strip_blanks does) or as a
                         JSON array of the two names, which json_input.c joins
                         with a comma -- the parser sees the same text
  required  True, False, or a string naming a conditional rule:
              "either"   detail_output OR output, one of the two (ERROR[21])
              "mpi"      required only in a build with MPI2 or OPENMP
                         (ERROR[27]); the sequential `_SEC` inputs omit it
  enum      tuple of the only accepted values, or None
  notes     what the parser does with it, including the ERROR[nn] it exits with

MOST NUMERIC FIELDS ALSO ACCEPT THE STRING "default", which the parser maps to
the same sentinel as an absent element (-1 almost everywhere, 5000 for evalmax).
`accepts_default()` below is the exception list, not a blanket rule: `solver`,
`typebench`, `seed`, `maxevaluation`, `vtr`, `n_run` and every `problem` field
are read WITHOUT the "default" test, so `"solver": "default"` is ERROR[13] and
`"dim": "default"` is ERROR[44].

KEYS BEGINNING WITH "_" ARE COMMENTS. json_input.c removes them, with whatever
they hold, before it reads the document, and the schema allows them in every
object (patternProperties "^_"). No field of the table may begin with "_", and
no field of a block may be called "x", the key json_input.c reserves in every
object for the element's text: table_violations() says so and importing this
file asserts it.
"""

import json
import os
import re
import sys

# ---------------------------------------------------------------------------
# enums, each copied from the one place in the C that enforces it
# ---------------------------------------------------------------------------

# input_module.c, load_configuration_from_doc: the nine names <method name=...>
# accepts. Anything else is ERROR[12]; there is no tenth and no alias, so
# "lshade" -- a plausible spelling of "shade" -- is rejected, which is the point.
METHOD_NAMES = (
    "ScatterSearch",
    "shade",
    "CeSS",
    "saCeSS",
    "coshade",
    "saCDE",
    "hyper",
    "aCeSS_dist",
    "eSSm",
)

# input_module.c, load_configuration_from_doc: <parallelization name=...>.
PARALLELIZATION_NAMES = ("island", "cooperative")

# input_module.c, extract_element_method_ScatterSearch: the whitelist of BOTH
# local-solver slots, <solver> and <finish>. localsolver.f90 dispatches the two
# through one table, so there is one list; <finish> was simply never checked
# against it, and a typo there turned the final refinement into a no-op.
# The empty string is in the list because that is what an ABSENT <solver> is set
# to, and an input may write it. `ipopt` is NOT in the list on purpose: its
# dispatch branch in localsolver.f90 is commented out, so accepting it here made
# it a silent no-op. Anything outside the list is ERROR[13].
# fides/fides.gn run on fides-cpp (parPE's tree, callfides_) and fidesc/fidesc.gn
# on fidesc, the C translation of fides 0.8.2 vendored in src/fidesc (callfidesc_).
# The two .gn names also need a class with residuals (ERROR[47], input_module.c).
LOCAL_SOLVERS = (
    "nl2sol.dn2gb",
    "nl2sol.dn2fb",
    "dhc",
    "misqp",
    "nlopt.SBPLX",
    "nlopt.BOBYQA",
    "nlopt.PRAXIS",
    "nlopt.LBFGS",
    "nlopt.VAR1",
    "cmaes",
    "fides",
    "fides.gn",
    "fidesc",
    "fidesc.gn",
    "",
)

# ---------------------------------------------------------------------------
# the table: section path -> [(name, type, required, enum, notes)]
# The path is the dotted JSON path of the enclosing object; "" is the document.
# ---------------------------------------------------------------------------

FIELDS = {
    "": [
        ("run",             "section", True,  None, "the run block; ERROR[28] when missing"),
        ("method",          "section", True,  None, "the solver block; ERROR[29] when missing"),
        ("parallelization", "section", "mpi", None, "ERROR[27] in an MPI2/OPENMP build; absent from the sequential _SEC inputs"),
        ("problem",         "section", True,  None, "the problem block; ERROR[34] when missing"),
    ],

    "run": [
        ("typebench",         "str",     True,     None, "benchmark family; validated later by setup_benchmarks_HPC (ERROR[10]), not here. ERROR[17] when missing"),
        ("id",                "int",     True,     None, "benchmark number inside the family; ERROR[18] when missing"),
        ("log_scale",         "int",     True,     None, "0/1, draw new points log-uniformly (the sampling space of sampling_space.c); ERROR[20] when missing"),
        ("log_search",        "int",     False,    (0, 1), "0/1, ScatterSearch and shade search the sampling space itself and only the objective and the outputs see natural x; absent means 0, anything but 0 or 1 is ERROR[44]; refused at setup with ERROR[66] (another method, <log_scale> 0, integer variables) or ERROR[67] (a local solver off sampling_space.c's log_search_solvers, which holds every name of <solver>'s list -- dhc, nl2sol.dn2gb, nl2sol.dn2fb, misqp, nlopt.SBPLX, nlopt.BOBYQA, nlopt.PRAXIS, nlopt.LBFGS, nlopt.VAR1, cmaes, fides, fides.gn, fidesc, fidesc.gn -- so an input cannot reach it)"),
        ("detail_output",     "int",     "either", None, "0/1, keep the CSVs and logfiles; wins over <output> when both appear"),
        ("output",            "int",     "either", None, "legacy spelling of detail_output; one of the two is required (ERROR[21])"),
        ("verbose",           "int",     True,     None, "0/1; ERROR[22] when missing"),
        ("hdf5_output",       "int",     False,    None, "0/1, merge everything into results.h5; absent means 0"),
        ("json_output",       "int",     False,    None, "0/1, merge the same thing into results.json; absent means 0"),
        ("logfile",           "int",     False,    None, "0/1, write the per-rank logfile_id<N> (and embed it in the merged results); absent means 1"),
        ("seed",              "int",     False,    None, "positive seed for every random stream; absent means 0 (clock+pid). A negative value is ERROR[44]; \"default\" is NOT accepted"),
        ("local_search",      "int",     True,     None, "0/1, run the local solver at all; ERROR[23] when missing"),
        ("stopping_criteria", "section", True,     None, "nested INSIDE run, as in the XML; ERROR[42] when missing"),
    ],

    "run.stopping_criteria": [
        ("maxevaluation", "num", True,  None, "evaluation budget: the run's total over all ranks for saCeSS and COSHADE, a per-rank extrapolation (own count x evaluating ranks) for the other MPI methods; read as a double so 1e10 is legal; ERROR[19] when missing"),
        ("maxtime",       "num", False, None, "wall-clock budget in seconds; absent parses to -1"),
        ("vtr",           "num", True,  None, "value to reach; ERROR[30] when missing"),
        ("n_run",         "int", False, None, "independent repetitions; absent means 1, and anything below 1 is clamped to 1"),
    ],

    "method": [
        ("@name",          "str",     True,  METHOD_NAMES, "the XML name attribute; ERROR[12] outside the list, exit 13 when the attribute is missing"),
        ("user_options",   "section", False, None, "absent gives every field its -1 sentinel"),
        ("global_options", "section", False, None, "absent gives every field its -1 sentinel"),
        ("local_options",  "section", False, None, "absent is NOT the same as empty: it sets n1 to -2, which is how the Fortran learns there is no local search to configure"),
    ],

    "method.user_options": [
        ("weight",          "int", False, None, "objective weight"),
        ("tolc",            "num", False, None, "constraint tolerance"),
        ("prob_bound",      "num", False, None, "probability of sampling a bound"),
        ("nstuck_solution", "int", False, None, "stuck-solution counter"),
        ("strategy",        "int", False, None, "search strategy"),
        ("inter_save",      "int", False, None, "save interval"),
    ],

    "method.global_options": [
        ("dim_ref",          "int", False, None,   "reference-set dimension"),
        ("ndiverse",         "int", False, None,   "size of the diverse set"),
        ("initiate",         "int", False, None,   "reference-set initialisation"),
        ("combination",      "int", False, (1, 2), "combination scheme; every Fortran kernel branches on .eq. 1 / .eq. 2 with no else, so anything else is ERROR[44]"),
        ("regenerate",       "int", False, None,   "reference-set regeneration"),
        ("delete",           "str", False, None,   "deletion scheme; \"default\" and an absent element both give the empty string"),
        ("intens",           "int", False, None,   "intensification period"),
        ("tolf",             "num", False, None,   "objective tolerance"),
        ("diverse_criteria", "int", False, None,   "diversity criterion"),
        ("tolx",             "num", False, None,   "variable tolerance"),
        ("n_stuck",          "int", False, None,   "stuck iterations before restart"),
    ],

    "method.local_options": [
        ("solver",             "str", False, LOCAL_SOLVERS, "local solver; ERROR[13] outside the list. NOTE the \"default\" test every sibling has is NOT applied here, so \"default\" is itself ERROR[13]"),
        ("finish",             "str", False, LOCAL_SOLVERS, "solver for the final refinement, from the same list as <solver> because localsolver.f90 dispatches both through one table; ERROR[13] outside it. UNLIKE <solver> it does take \"default\", which is how every other field of this block spells \"absent\""),
        ("local_solvers",      "pair", False, LOCAL_SOLVERS, "EXACTLY TWO names from the <solver> list: the pair a roulette (shade, coshade) draws between, as the XML's comma-separated string (\"dhc, nl2sol.dn2gb\") or a JSON array of the two names; ERROR[13] with fewer or more names, with a name outside the list, or together with a non-empty <solver>. There is no default, and \"default\" is ERROR[13] like any other name outside the list: a roulette without this field is an error"),
        ("tol",                "int", False, None,          "local-solver tolerance level"),
        ("iterprint",          "int", False, None,          "0/1, print local-solver iterations"),
        ("n1",                 "int", False, None,          "evaluations before the first local search"),
        ("n2",                 "int", False, None,          "evaluations between local searches"),
        ("balance",            "num", False, None,          "quality/diversity balance"),
        ("evalmax",            "int", False, None,          "evaluations per local search; absent means 5000, not -1"),
        ("bestx",              "int", False, None,          "0/1, always start from the best point"),
        ("merit_filter",       "int", False, None,          "0/1"),
        ("distance_filter",    "int", False, None,          "0/1"),
        ("thfactor",           "num", False, None,          "merit-filter threshold factor"),
        ("maxdistfactor",      "num", False, None,          "distance-filter factor"),
        ("wait_maxdist_limit", "int", False, None,          "iterations before the distance filter relaxes"),
        ("wait_th_limit",      "int", False, None,          "iterations before the merit filter relaxes"),
    ],

    "parallelization": [
        ("@name",               "str", True,  PARALLELIZATION_NAMES, "the XML name attribute; ERROR[9] outside the list, ERROR[13] when the attribute is missing"),
        ("reception_threshold", "int", False, None, "absent means 1"),
        ("evals_threshold",     "int", False, None, "absent means 1000"),
        ("mult_num_sendSol",    "int", False, None, "absent means 10"),
        ("minimum_num_sendSol", "int", False, None, "absent means 20"),
        ("migration_max_time",  "num", False, None, "seconds; absent means 10.0"),
    ],

    "problem": [
        ("dim",     "int",    True,  None, "number of decision variables; ERROR[35] when missing"),
        ("ineq",    "int",    True,  None, "number of inequality constraints; ERROR[24] when missing"),
        ("neq",     "int",    True,  None, "number of equality constraints; ERROR[24] when missing"),
        ("int_var", "int",    True,  None, "number of integer variables; ERROR[25] when missing"),
        ("bin_var", "int",    True,  None, "number of binary variables; ERROR[26] when missing"),
        ("lb",      "vec",    True,  None, "lower bounds, exactly dim values or ERROR[37]; ERROR[36]/[38] when missing"),
        ("ub",      "vec",    True,  None, "upper bounds, exactly dim values or ERROR[37]; ERROR[36]/[38] when missing"),
        ("cl",      "vec",    False, None, "lower constraint bounds, exactly ineq values; REQUIRED together with cu when ineq > 0 (ERROR[38])"),
        ("cu",      "vec",    False, None, "upper constraint bounds, exactly ineq values; REQUIRED together with cl when ineq > 0 (ERROR[38])"),
        ("point",   "points", False, None, "initial points, each of exactly dim values (ERROR[37]); an optional fx attribute carries its known objective value, and DBL_MAX stands for \"not known\""),
    ],
}

# <point> IS THE ONE ELEMENT WITH BOTH AN ATTRIBUTE AND A VALUE, so when it is
# written as an object it has keys of its own, and they are not fields of
# `problem`: `@fx` is the attribute and `x` is the reserved key json_input.c
# gives the element's text. They live here rather than in FIELDS because the
# object is an ITEM of `problem.point`, not a section of the document -- but the
# generated C table lists them under the path "problem.point" so that an
# unknown-key check has one place to ask.
POINT_OBJECT_KEYS = (
    ("@fx", "num", False, None, "the objective value at this point, finite; absent means DBL_MAX, \"not known\""),
    ("x",   "num", True,  None, "the coordinates: the TEXT of the <point> element, exactly dim values, each finite"),
)

def table_violations(fields=None, point_keys=None):
    """The rules the table's consumers rely on and nothing else would catch,
    one line per violation, [] when there is none:

      * NO FIELD BEGINS WITH "_". json_input.c removes every such key as a
        comment before it reads the document (json_strip_comments) and the
        schema allows one anywhere, so a field spelled that way could never be
        set from a JSON input -- and would validate as a comment.
      * NO FIELD OF A BLOCK IS CALLED "x". json_input.c reserves that key in
        every object for the TEXT of the element (JSON_TEXT_KEY), so such a
        field would become text inside the block, which the parser never
        reads. Only a <point> object has it, because a point's text is its
        coordinates."""
    fields = FIELDS if fields is None else fields
    point_keys = POINT_OBJECT_KEYS if point_keys is None else point_keys
    bad = []
    for section, entries in fields.items():
        for name, _t, _r, _e, _n in entries:
            where = "%s.%s" % (section, name) if section else name
            if name.startswith("_"):
                bad.append("%s begins with _, which json_input.c drops as a comment" % where)
            if name == "x":
                bad.append("%s is x, the key json_input.c gives an element's text" % where)
    for name, _t, _r, _e, _n in point_keys:
        if name.startswith("_"):
            bad.append("problem.point.%s begins with _, which json_input.c drops as a "
                       "comment" % name)
    return bad


_VIOLATIONS = table_violations()
assert not _VIOLATIONS, "tools/input_fields.py breaks its own rules: %s" % _VIOLATIONS


# ---------------------------------------------------------------------------
# --dump-config, against this table (validation/test_dump_completeness.py)
#
# The key a field must have in the dump is the last component of its section
# path, a dot, and its name without the '@': run.typebench,
# stopping_criteria.maxtime, local_options.solver, method.name. DUMP_ALIASES
# lists the four fields whose key is something else. DUMP_ONLY lists the keys
# the dump prints that are no field of the input at all; the docstring above
# says why each of them is not in the whitelist. Neither table reaches the
# generated schema or the C header.
# ---------------------------------------------------------------------------
DUMP_ALIASES = {
    ("run", "output"): "run.detail_output",          # the legacy spelling fills the same field
    ("problem", "point"): "problem.point[000]",      # one key per point, zero-padded index
    ("problem.point", "x"): "problem.point[000]",    # the text of a <point>
    ("problem.point", "@fx"): "problem.point[000].fx",
}

DUMP_ONLY = (
    "run.use_amigo",                       # a constant the loader assigns
    "run.init_repetition",                 # a constant the loader assigns
    "run.output_internal",                 # detail_output || hdf5_output || json_output
    "problem.number_init_sol",             # how many <point>s there are
    "parallelization.migration_size",      # the eight members extract_element_parallelization
    "parallelization.migration_freq_ite",  # sets to a known state and never reads
    "parallelization.max_time",
    "parallelization.commu",
    "parallelization.islandstrategy",
    "parallelization.topology",
    "parallelization.SelectionPolicy",
    "parallelization.ReplacePolicy",
)

# The sections whose numeric fields are compared against the literal "default"
# before being parsed. Everything else reads its element straight through
# hpcopt_int_field / hpcopt_num_field, where "default" is ERROR[44].
DEFAULT_AWARE_SECTIONS = (
    "method.user_options",
    "method.global_options",
    "method.local_options",
)

# ...with two holes inside them: <solver> and <local_solvers> are read with no
# "default" test at all.
NO_DEFAULT = (("method.local_options", "solver"),
              ("method.local_options", "local_solvers"))


def accepts_default(section, name):
    """Does the parser map the string "default" to the absent-value sentinel?"""
    if (section, name) in NO_DEFAULT:
        return False
    return section in DEFAULT_AWARE_SECTIONS


# ---------------------------------------------------------------------------
# JSON Schema (draft-07)
# ---------------------------------------------------------------------------

# One number as the input may write it. `d`/`D` is the Fortran exponent marker
# that hpcopt_num_parse rewrites to `e` -- sixteen shipped inputs spell their
# bounds `5d0` -- and the infinity spellings are the ones strtod takes.
_NUM = (r"[+-]?(?:(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?"
        r"|[iI][nN][fF](?:[iI][nN][iI][tT][yY])?)")
_FINITE = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?"
_SP = r"[ \t\r\n]*"

SCHEMA_ID = "https://github.com/lib_hpcopt/inputs/json/schema.json"


def _sect_def(path):
    return "section_" + (path.replace(".", "_") if path else "root")


def _scalar_ref(ftype, enum, section, name):
    """the schema fragment for one non-section field"""
    if ftype == "str":
        if enum is not None:
            # `finish` is the case: the same solver list as `solver`, but read
            # through the "default" test every other field of its block has, so
            # the literal is a legal value here and ERROR[13] one row above.
            # Driven by accepts_default() rather than written into the enum, so
            # that the one list stays the one list.
            values = list(enum)
            if accepts_default(section, name):
                values.append("default")
            return {"enum": values}
        return {"type": "string"}
    if ftype == "pair":
        # local_solvers. The string is what the XML writes, the array what a JSON
        # author writes; json_input.c comma-joins the array, so the parser reads
        # the same text either way. The empty name is in LOCAL_SOLVERS because it
        # is an absent <solver>; it is not a member of a pair.
        names = [n for n in enum if n]
        alt = "|".join(re.escape(n) for n in names)
        return {"anyOf": [
            {"type": "string",
             "pattern": "^%s(?:%s)%s,%s(?:%s)%s$" % (_SP, alt, _SP, _SP, alt, _SP)},
            {"type": "array", "minItems": 2, "maxItems": 2, "items": {"enum": names}},
        ]}
    if ftype == "vec":
        return {"$ref": "#/definitions/vector"}
    if ftype == "points":
        return {"$ref": "#/definitions/point_field"}
    if ftype == "int":
        if enum is not None:
            base = {"anyOf": [
                {"type": "integer", "enum": list(enum)},
                {"type": "string",
                 "pattern": "^%s(?:%s)%s$" % (_SP, "|".join(str(e) for e in enum), _SP)},
            ]}
            if accepts_default(section, name):
                base["anyOf"].append({"const": "default"})
            return base
        if name == "seed":
            # the one bounded integer: hpcopt_int_field takes it and then
            # extract_element_test refuses a negative value with ERROR[44]
            return {"$ref": "#/definitions/int_field_nonneg"}
        return {"$ref": "#/definitions/int_field_default"
                if accepts_default(section, name) else "#/definitions/int_field"}
    if ftype == "num":
        return {"$ref": "#/definitions/num_field_default"
                if accepts_default(section, name) else "#/definitions/num_field"}
    raise AssertionError("unknown field type %r" % (ftype,))


def build_schema():
    defs = {}

    # An INTEGER field. A JSON number is accepted when it is whole because
    # json_input.c prints a whole double as an integer (2.0 reaches the parser
    # as "2"); a boolean is accepted because it is emitted as 1/0, which is what
    # the 0/1 flags already hold; a string is accepted in the spelling strtol
    # takes, which is base 10 and nothing else -- "1e10" in an integer field is
    # ERROR[44], and the pattern says so.
    defs["int_field"] = {
        "description": "integer field (hpcopt_int_field: strtol base 10)",
        "anyOf": [
            {"type": "integer"},
            {"type": "number", "multipleOf": 1},
            {"type": "boolean"},
            {"type": "string", "pattern": "^%s[+-]?[0-9]+%s$" % (_SP, _SP)},
        ],
    }
    defs["int_field_default"] = {
        "description": "integer field that also accepts the literal \"default\"",
        "anyOf": [defs["int_field"], {"const": "default"}],
    }
    defs["int_field_nonneg"] = {
        "description": "integer field that must not be negative (ERROR[44])",
        "anyOf": [
            {"type": "integer", "minimum": 0},
            {"type": "number", "multipleOf": 1, "minimum": 0},
            {"type": "boolean"},
            {"type": "string", "pattern": "^%s[+]?[0-9]+%s$" % (_SP, _SP)},
        ],
    }

    # A DOUBLE field. hpcopt_num_field refuses an infinity and a NaN, so the
    # string spelling here is the finite one; the bounds use "vector" below,
    # which does allow it.
    defs["num_field"] = {
        "description": "double field (hpcopt_num_field: finite, Fortran 5d0 accepted)",
        "anyOf": [
            {"type": "number"},
            {"type": "boolean"},
            {"type": "string", "pattern": "^%s(?:%s)%s$" % (_SP, _FINITE, _SP)},
        ],
    }
    defs["num_field_default"] = {
        "description": "double field that also accepts the literal \"default\"",
        "anyOf": [defs["num_field"], {"const": "default"}],
    }

    # One coordinate of a vector: hpcopt_num_bound, where an infinite side is a
    # legitimate thing to write and five templates write it.
    defs["bound_scalar"] = {
        "description": "one bound (hpcopt_num_bound: an infinity is legal here)",
        "anyOf": [
            {"type": "number"},
            {"type": "string", "pattern": "^%s(?:%s)%s$" % (_SP, _NUM, _SP)},
        ],
    }
    # A vector is written either as a JSON array of numbers (readable) or as the
    # single comma-separated string the XML uses (which is how "5d0" survives),
    # or -- one value -- as a plain number: json_input.c writes a scalar as the
    # element's text, so "cu": 4 is <cu>4</cu>, which is how the generator writes
    # the <cu> 4 </cu> of the three shipped inputs with <ineq> 1.
    # A boolean is NOT a coordinate: json_input.c refuses one inside an array on
    # purpose, because turning it into 1 would put a value in <lb> nobody wrote.
    defs["vector"] = {
        "description": "comma-separated doubles: a JSON array, the XML string, or one number",
        "anyOf": [
            {"type": "string",
             "pattern": "^%s(?:%s)(?:%s,%s(?:%s))*%s$" % (_SP, _NUM, _SP, _SP, _NUM, _SP)},
            {"type": "array", "minItems": 1, "items": {"$ref": "#/definitions/bound_scalar"}},
            {"type": "number"},
        ],
    }
    # A POINT IS NOT A BOUND. Its coordinates and its fx go through
    # hpcopt_num_FIELD, not hpcopt_num_bound, so an infinity is refused there --
    # `-inf` is a legitimate thing to say about a side of a box and nothing at
    # all to say about where the search should start, or about the objective
    # value found there.
    defs["point_scalar"] = {
        "description": "one point coordinate (hpcopt_num_field: finite)",
        "anyOf": [
            {"type": "number"},
            {"type": "string", "pattern": "^%s(?:%s)%s$" % (_SP, _FINITE, _SP)},
        ],
    }
    defs["point_vector"] = {
        "description": "the coordinates of one point: a JSON array, the XML string, "
                       "or one number (a problem of dimension 1)",
        "anyOf": [
            {"type": "string",
             "pattern": "^%s(?:%s)(?:%s,%s(?:%s))*%s$" % (_SP, _FINITE, _SP, _SP, _FINITE, _SP)},
            {"type": "array", "minItems": 1, "items": {"$ref": "#/definitions/point_scalar"}},
            {"type": "number"},
        ],
    }
    # <point fx="...">v,v,...</point> written as an object: "@fx" is the
    # attribute and "x" is the element text -- the one key json_input.c
    # reserves, in EVERY object and not only in this one.
    # a comment: json_input.c removes every key beginning with "_" before it reads
    # the document, so the schema accepts one anywhere and says nothing about it
    comment = {"description": "a comment: json_input.c drops every key that begins "
                              "with _ before it reads the document, whatever it holds"}
    defs["point_object"] = {
        "type": "object",
        "patternProperties": {"^_": comment},
        "properties": {
            # the fx attribute is a bound and not a num_field: DBL_MAX is what
            # an absent one means, and an infinite known value is no stranger
            # than an infinite bound
            "@fx": dict({"$ref": "#/definitions/point_scalar"},
                        description=POINT_OBJECT_KEYS[0][4]),
            "x": dict({"$ref": "#/definitions/point_vector"},
                      description=POINT_OBJECT_KEYS[1][4]),
        },
        "required": [n for n, _, r, _, _ in POINT_OBJECT_KEYS if r is True],
        "additionalProperties": False,
    }
    # All four shapes json_input.c accepts: one vector, one object, a list of
    # vectors, or a list of objects.
    defs["point_field"] = {
        "description": "one initial point, or several",
        "anyOf": [
            {"$ref": "#/definitions/point_vector"},
            {"$ref": "#/definitions/point_object"},
            {"type": "array", "minItems": 1, "items": {
                "anyOf": [
                    {"type": "array", "minItems": 1,
                     "items": {"$ref": "#/definitions/point_scalar"}},
                    {"$ref": "#/definitions/point_object"},
                ]}},
        ],
    }

    for path, fields in FIELDS.items():
        props = {}
        required = []
        for name, ftype, req, enum, notes in fields:
            if ftype == "section":
                child = path + "." + name if path else name
                frag = {"$ref": "#/definitions/" + _sect_def(child)}
            else:
                frag = dict(_scalar_ref(ftype, enum, path, name))
            frag["description"] = notes
            props[name] = frag
            if req is True:
                required.append(name)
        node = {
            "type": "object",
            "patternProperties": {"^_": comment},
            "properties": props,
            # THE WHITELIST IS THE POINT. A key that is not here is a key the
            # parser does not read, and an input that sets it is an input whose
            # author believes something that is not true -- which is exactly
            # what a <maxtime> at run level was for years.
            "additionalProperties": False,
        }
        if required:
            node["required"] = required
        # detail_output OR output, the one either/or rule in the grammar
        if any(r == "either" for _, _, r, _, _ in fields):
            node["anyOf"] = [{"required": [n]}
                             for n, _, r, _, _ in fields if r == "either"]
        defs[_sect_def(path)] = node

    root = dict(defs.pop(_sect_def("")))
    schema = {
        "$schema": "http://json-schema.org/draft-07/schema#",
        "$id": SCHEMA_ID,
        "title": "lib_hpcopt JSON input",
        "description": (
            "Generated by tools/input_fields.py --emit-schema. DO NOT EDIT BY HAND. "
            "The document mirrors the classic XML input 1:1: an object key is an "
            "element, a key starting with @ is an attribute of the enclosing element, "
            "and \"x\" is the text of an element written as an object. Absent is how "
            "a field is left unset -- null is not accepted anywhere."),
        "definitions": defs,
    }
    schema.update(root)
    return schema


# ---------------------------------------------------------------------------
# C header
# ---------------------------------------------------------------------------

def _c_str(s):
    out = []
    for ch in s:
        if ch == "\\":
            out.append("\\\\")
        elif ch == '"':
            out.append('\\"')
        else:
            out.append(ch)
    return '"' + "".join(out) + '"'


def build_header():
    lines = []
    w = lines.append
    w("/* input_fields.h -- the whitelist of every field the input parser reads.")
    w(" *")
    w(" * GENERATED by tools/input_fields.py --emit-c. DO NOT EDIT BY HAND: edit the")
    w(" * table in that file and regenerate, or this header and inputs/json/schema.json")
    w(" * stop describing the same grammar -- and the unknown-key check then disagrees")
    w(" * with the schema that is supposed to be its documentation.")
    w(" *")
    w(" * A section path is the dotted path of the ENCLOSING object (\"\" is the")
    w(" * document); a key beginning with '@' is an XML attribute of that element.")
    w(" */")
    w("#ifndef HPCOPT_INPUT_FIELDS_H")
    w("#define HPCOPT_INPUT_FIELDS_H")
    w("")
    w("#include <string.h>")
    w("")
    w("typedef struct {")
    w("    const char *path;           /* dotted path of the enclosing object, \"\" for the document */")
    w("    const char *const *keys;    /* NULL-terminated */")
    w("} hpcopt_input_section;")
    w("")

    tables = [(path, FIELDS[path]) for path in [""] + [p for p in FIELDS if p]]
    # the keys of a <point> written as an object, under the path of the field
    # whose items they are
    tables.append(("problem.point", POINT_OBJECT_KEYS))
    for path, fields in tables:
        w("static const char *const hpcopt_keys_%s[] = {" % _sect_def(path))
        for name, ftype, req, enum, notes in fields:
            w("    %s," % _c_str(name))
        w("    NULL")
        w("};")
        w("")

    w("static const hpcopt_input_section hpcopt_input_sections[] = {")
    for path, _fields in tables:
        w("    { %s, hpcopt_keys_%s }," % (_c_str(path), _sect_def(path)))
    w("    { NULL, NULL }")
    w("};")
    w("")

    for cname, values, comment in (
        ("hpcopt_method_names", METHOD_NAMES,
         "<method name=...>: ERROR[12] outside this list"),
        ("hpcopt_parallelization_names", PARALLELIZATION_NAMES,
         "<parallelization name=...>: ERROR[9] outside this list"),
        ("hpcopt_local_solvers", LOCAL_SOLVERS,
         "<solver>: ERROR[13] outside this list; \"default\" is NOT accepted here"),
    ):
        w("/* %s */" % comment)
        w("static const char *const %s[] = {" % cname)
        for v in values:
            w("    %s," % _c_str(v))
        w("    NULL")
        w("};")
        w("")

    w("/* the NULL-terminated key list of one section, or NULL when the path is not a")
    w(" * section of the grammar. static inline so that a translation unit including")
    w(" * this header without using every table does not warn about the unused ones. */")
    w("static inline const char *const *hpcopt_input_keys(const char *path)")
    w("{")
    w("    const hpcopt_input_section *s;")
    w("    if (path == NULL) return NULL;")
    w("    for (s = hpcopt_input_sections; s->path != NULL; s++)")
    w("        if (strcmp(s->path, path) == 0) return s->keys;")
    w("    return NULL;")
    w("}")
    w("")
    w("/* 1 when `key` is a field the parser reads inside `path`. An unknown SECTION")
    w(" * answers 0 for every key, which is what the caller wants: it cannot vouch for")
    w(" * a key inside a block that is not in the grammar either. */")
    w("static inline int hpcopt_input_is_known(const char *path, const char *key)")
    w("{")
    w("    const char *const *k = hpcopt_input_keys(path);")
    w("    if (k == NULL || key == NULL) return 0;")
    w("    for (; *k != NULL; k++)")
    w("        if (strcmp(*k, key) == 0) return 1;")
    w("    return 0;")
    w("}")
    w("")
    w("/* 1 when `value` is in a NULL-terminated list such as hpcopt_local_solvers. */")
    w("static inline int hpcopt_input_in_list(const char *const *list, const char *value)")
    w("{")
    w("    if (list == NULL || value == NULL) return 0;")
    w("    for (; *list != NULL; list++)")
    w("        if (strcmp(*list, value) == 0) return 1;")
    w("    return 0;")
    w("}")
    w("")
    w("#endif /* HPCOPT_INPUT_FIELDS_H */")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------

def schema_text():
    return json.dumps(build_schema(), indent=2, sort_keys=False) + "\n"


def _repo_root():
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _check():
    root = _repo_root()
    bad = 0
    for rel, text in (("inputs/json/schema.json", schema_text()),
                      ("include/input/input_fields.h", build_header())):
        path = os.path.join(root, rel)
        try:
            with open(path, "r") as fh:
                on_disk = fh.read()
        except IOError as exc:
            print("FAIL: %s: %s" % (rel, exc))
            bad = 1
            continue
        if on_disk != text:
            print("FAIL: %s is not what tools/input_fields.py generates today." % rel)
            print("      Regenerate it in the same commit as the table:")
            print("        python3 tools/input_fields.py --emit-schema > inputs/json/schema.json")
            print("        python3 tools/input_fields.py --emit-c      > include/input/input_fields.h")
            bad = 1
        else:
            print("OK: %s matches the table" % rel)
    return bad


def main(argv):
    if len(argv) != 2 or argv[1] not in ("--emit-schema", "--emit-c", "--check"):
        sys.stderr.write("usage: input_fields.py --emit-schema | --emit-c | --check\n")
        return 2
    if argv[1] == "--emit-schema":
        sys.stdout.write(schema_text())
        return 0
    if argv[1] == "--emit-c":
        sys.stdout.write(build_header())
        return 0
    return _check()


if __name__ == "__main__":
    sys.exit(main(sys.argv))
