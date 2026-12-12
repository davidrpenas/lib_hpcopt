#!/usr/bin/env python3
"""Helpers shared by the input-parity tests (blocks 1u, 1us, 1um, 1ud).

Nothing here decides a verdict; it runs --dump-config and puts what comes back
into the form the tests compare. The two things it is careful about:

  * BYTES. The dump is the parser's output and nothing promises it is UTF-8
    (a dangling pointer once printed raw heap bytes), so it is compared as
    bytes and decoded only for printing.
  * THE TWO SPELLINGS OF ONE WARNING. An unknown field is reported on both
    routes, by design in each route's own words: the XML one says
    'unknown element <k> in <section>', the JSON one 'unknown key "k" in
    "a.section"' (json_input.c turns the XML walk off so that a JSON author is
    told about the key they wrote). stderr_signature() makes the two the same
    line, so that every OTHER difference between the routes' stderr is a real
    one.
"""
import re
import subprocess
import xml.etree.ElementTree as ET

# input_module.c refuses these two in an MPI build (ERROR[31]) and the other
# seven in a build without MPI (ERROR[32]), before any configuration is printed.
SEQUENTIAL_METHODS = ("ScatterSearch", "shade")

# A saCeSS input every build can be asked about (shipped, and the fixture of
# block 1p): an MPI build dumps it, a sequential one refuses it with ERROR[32].
PROBE_INPUT = "inputs/bbob_validate.xml"


def method_of(xml_path):
    """the <method name=...> of an XML input, or None"""
    try:
        m = ET.parse(xml_path).getroot().find("method")
    except ET.ParseError:
        return None
    return None if m is None else m.get("name")


def detect_build(binary, probe_xml=PROBE_INPUT):
    """'mpi' or 'seq', ASKED of the binary rather than configured: an MPI build
    dumps a saCeSS input and a sequential one refuses it with ERROR[32]."""
    rc, _, _ = dump(binary, probe_xml)
    if rc == 0:
        return "mpi"
    if rc == 32:
        return "seq"
    raise RuntimeError("cannot tell the build of %s: a saCeSS input exited %d" % (binary, rc))


def refused_by(build, method):
    """the exit code this build refuses this method with, or None"""
    if build == "mpi" and method in SEQUENTIAL_METHODS:
        return 31
    if build == "seq" and method is not None and method not in SEQUENTIAL_METHODS:
        return 32
    return None


def dump(binary, path):
    """--dump-config <path> -> (rc, stdout bytes, stderr bytes)"""
    p = subprocess.run([binary, "--dump-config", path],
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return p.returncode, p.stdout, p.stderr


def text(raw):
    return raw.decode("utf-8", "replace")


_XML_UNKNOWN = re.compile(r'^WARNING: unknown element <([^>]*)> in <([^>]*)> ignored$')
_JSON_UNKNOWN = re.compile(r'^WARNING: unknown key "([^"]*)" in "([^"]*)" ignored$')


def stderr_signature(err):
    """stderr as lines, with both spellings of the unknown-field warning reduced
    to 'unknown <key> in <enclosing element>'. The XML walk names the enclosing
    ELEMENT (the root is <xml>); the JSON one names the dotted path, or
    "(document)" for the root."""
    out = []
    for line in text(err).splitlines():
        m = _XML_UNKNOWN.match(line)
        if m:
            out.append("unknown %s in %s" % (m.group(1), m.group(2)))
            continue
        m = _JSON_UNKNOWN.match(line)
        if m:
            where = m.group(2)
            leaf = "xml" if where == "(document)" else where.rsplit(".", 1)[-1]
            out.append("unknown %s in %s" % (m.group(1), leaf))
            continue
        out.append(line)
    return out


def first_differences(a, b, limit=6):
    """the first differing lines of two outputs, for a report"""
    out, al, bl = [], text(a).splitlines(), text(b).splitlines()
    for k in range(max(len(al), len(bl))):
        x = al[k] if k < len(al) else "<eof>"
        y = bl[k] if k < len(bl) else "<eof>"
        if x != y:
            out.append("xml : %s" % x)
            out.append("json: %s" % y)
            if len(out) >= 2 * limit:
                out.append("... (truncated)")
                break
    return "\n".join(out)
