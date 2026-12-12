#!/usr/bin/env python3
"""derive_input.py -- a run input from a JSON template and key-path overrides.

    python3 tools/derive_input.py inputs/AMIGO/TEMPLATE_B2_SACESS.json run/input.json \\
        --set run.output=0 --set run.local_search=1 \\
        --set run.stopping_criteria.maxtime=10800 --set run.stopping_criteria.vtr=-1e100 \\
        --set method.@name=coshade --set method.local_options.solver= \\
        --set "method.local_options.local_solvers=dhc, nl2sol.dn2gb" \\
        --set run.seed=20260903 --set run.hdf5_output=1 --set run.logfile=0

WHY. The campaign drivers of 2026-09 built each run's input by editing an XML
template with sed: one -e per setting, then one grep per setting to prove it
had happened, because a pattern that matches nothing changes nothing and says
nothing. New campaigns start from the JSON twin of the template and name what
they change. A path that is not a field of the grammar (tools/input_fields.py)
is refused, so a typo is an error here and not a setting the run silently
lacks; a field the template does not have is added, so nothing has to be
inserted "before <verbose>". validation/test_derive_input.py (block 1ud) checks
that the settings of the two 2026-09-29 drivers, given here by name, give the
same configuration as their sed lines.

PATHS are the JSON keys joined with dots, an attribute with its "@":
run.seed, run.stopping_criteria.vtr, method.@name, parallelization.@name,
method.local_options.solver. A key beginning with "_" is a comment and may be
set anywhere.

VALUES are text, as on the XML side. A numeric field gets a JSON number when
tools/gen_json_inputs.py would write one for that text -- the round trip
through json_input.c is then exact -- and the text otherwise ("1e10", "5d0",
"-inf", "default"); a vector (lb, ub, cl, cu, point) is split on commas the
same way; a name (typebench, @name, solver, finish, delete, local_solvers)
keeps its text. --set-json PATH=JSON takes a JSON literal instead: the array
spelling of local_solvers, several points, a whole block. It keeps the same
guarantees: a key the grammar does not have anywhere inside the literal is
refused like a --set path (a key beginning with "_" is a comment and may hold
anything), and so are what the binary would not read -- a key written twice,
NaN or Infinity (not JSON; cJSON refuses them as a parse error), null, and a
block given as anything but an object. Every --set and --set-json is applied
in the order given, then every --unset.

Check the result before a job is spent on it:
    bin/paralleltestbed_CORE --dump-config run/input.json
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_json_inputs as gen   # noqa: E402
import input_fields as F        # noqa: E402


def _no_duplicates(what):
    """object_pairs_hook: json.loads keeps the LAST of two equal keys without a
    word, where json_input.c refuses the input naming the key"""
    def hook(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError("%s writes the key %r twice" % (what, key))
            obj[key] = value
        return obj
    return hook


def _no_constant(what):
    """parse_constant: json.loads reads NaN, Infinity and -Infinity, which are
    not JSON -- cJSON refuses them as a parse error, and json.dumps writes them
    back as they were"""
    def hook(name):
        raise ValueError("%s: %s is not JSON (RFC 8259 has no NaN or Infinity): "
                         "the binary refuses the file as a parse error" % (what, name))
    return hook


def load_json(text, what):
    """json.loads, refusing what the binary would: a key twice, NaN, Infinity"""
    return json.loads(text, object_pairs_hook=_no_duplicates(what),
                      parse_constant=_no_constant(what))


def field(path):
    """(type, section, name) of the field at a dotted path, or ValueError"""
    parts = path.split(".")
    if not path or "" in parts:
        raise ValueError("%r is not a key path" % path)
    section, name = ".".join(parts[:-1]), parts[-1]
    if name.startswith("_"):
        return "comment", section, name
    for n, ftype, _req, _enum, _notes in F.FIELDS.get(section, ()):
        if n == name:
            return ftype, section, name
    raise ValueError("%s is not a field of the input grammar (tools/input_fields.py)" % path)


def typed(path, text):
    """the JSON value a --set text becomes"""
    ftype, _section, name = field(path)
    if ftype == "section":
        raise ValueError("%s is a block: give it with --set-json" % path)
    if ftype in ("str", "pair", "comment"):
        return text
    # the field's type decides the reader, as in gen_json_inputs: "7.0" stays
    # text in an integer field, where the XML refuses it, and is 7.0 elsewhere
    if name in gen.VECTOR_TAGS and "," in text:
        return [gen.scalar(part, ftype) for part in text.split(",")]
    return gen.scalar(text, ftype)


POINT_KEYS = tuple(n for n, _t, _r, _e, _notes in F.POINT_OBJECT_KEYS)   # @fx, x


def check_value(path, value):
    """The keys inside a --set-json literal, against the grammar: in a block,
    the fields of that block; in a point object, @fx and x; in a field written
    as an object, its text key x. A comment key ("_...") may hold anything.
    null is refused anywhere -- json_input.c refuses it -- and so is a block
    given as anything but an object, which the parser would read as a block
    with no fields at all."""
    ftype = field(path)[0]
    if ftype != "comment":
        _check(path, path, ftype, value)


def _check(where, path, ftype, value):
    # where: the position named in a message, list indices included;
    # path: the dotted grammar path the keys are looked up under
    if value is None:
        raise ValueError("%s: null is not a value the binary reads; leave the "
                         "field out (--unset)" % where)
    if ftype == "section" and not isinstance(value, dict):
        raise ValueError("%s is a block: give it as a JSON object" % where)
    if isinstance(value, list):
        for i, item in enumerate(value):
            _check("%s[%d]" % (where, i), path, ftype, item)
        return
    if not isinstance(value, dict):
        return                                  # a number, a string, a boolean
    for key, item in value.items():
        if key.startswith("_"):
            continue                            # a comment holds anything
        sub = "%s.%s" % (where, key)
        if ftype == "section":
            child = path + "." + key
            _check(sub, child, field(child)[0], item)   # ValueError: not a field
        elif ftype == "points" and key in POINT_KEYS:
            _check(sub, path, "num", item)
        elif ftype != "points" and key == gen.TEXT_KEY:
            _check(sub, path, ftype, item)
        else:
            raise ValueError("%s is not a key the grammar has there (%s)" % (
                sub, "a point object has " + " and ".join(POINT_KEYS) if ftype == "points"
                else "a field written as an object has only its text, %r" % gen.TEXT_KEY))


def _section_node(doc, section, create):
    node = doc
    for part in section.split(".") if section else ():
        if part not in node:
            if not create:
                return None
            node[part] = {}
        node = node[part]
        if not isinstance(node, dict):
            raise ValueError("%s is not a block in the template" % part)
    return node


def derive(doc, settings, unsets):
    """settings: [(path, JSON value)] in order; unsets: [path]"""
    for path, value in settings:
        _t, section, name = field(path)
        _section_node(doc, section, True)[name] = value
    for path in unsets:
        _t, section, name = field(path)
        node = _section_node(doc, section, False)
        if node is None or name not in node:
            raise ValueError("%s is not in the template" % path)
        del node[name]
    return doc


class _Ordered(argparse.Action):
    """--set and --set-json into ONE list, in the order they were given"""
    def __call__(self, parser, ns, value, option_string=None):
        ns.settings.append((option_string, value))


def main(argv=None):
    ap = argparse.ArgumentParser(description="Derive a run input from a JSON template.")
    ap.add_argument("template")
    ap.add_argument("output", help='the derived input, or "-" for stdout')
    ap.add_argument("--set", action=_Ordered, metavar="PATH=VALUE", dest="ignored_set")
    ap.add_argument("--set-json", action=_Ordered, metavar="PATH=JSON", dest="ignored_json")
    ap.add_argument("--unset", action="append", default=[], metavar="PATH")
    ap.set_defaults(settings=[])
    a = ap.parse_args(argv)
    try:
        with open(a.template, encoding="utf-8") as f:
            doc = load_json(f.read(), "the template")
        settings = []
        for option, item in a.settings:
            path, eq, value = item.partition("=")
            if not eq:
                raise ValueError("%s %r: expected PATH=VALUE" % (option, item))
            if option == "--set-json":
                literal = load_json(value, "--set-json %s" % path)
                check_value(path, literal)
                settings.append((path, literal))
            else:
                settings.append((path, typed(path, value)))
        derive(doc, settings, a.unset)
        text = gen.dumps(doc)
    except (OSError, ValueError) as exc:
        sys.stderr.write("derive_input: %s\n" % exc)
        return 2
    if a.output == "-":
        sys.stdout.write(text)
    else:
        with open(a.output, "w", encoding="utf-8") as f:
            f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
