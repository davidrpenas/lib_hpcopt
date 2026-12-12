#!/usr/bin/env python3
"""Every field of the input grammar has a --dump-config key, and every key is a field.

--dump-config is what every XML/JSON parity check measures with (blocks 1p, 1r,
1u, 1us, 1um and 6): it prints experiment_total as sorted key=value lines and
the checks diff two dumps. A field the parser fills but the dump never prints is
invisible to ALL of them at once -- the two routes can disagree about it and
every parity block stays green. <local_solvers> was that field from the day it
was added: input_module.c fills loptions->local_solvers and hands it to Fortran,
dump_config.c never printed it, so the roulette pair of every shade and coshade
input was the one setting no parity test could see.

This closes the class, not the case. tools/input_fields.py is the table the
schema and the C whitelist are generated from; for every (section, field) in it
this asks the dump of one input that writes every section for the key the field
must produce (DUMP_ALIASES lists the four that are not "<section leaf>.<field>").
The reverse walk asks every printed key which field it comes from, so a key with
no field fails as well unless the table lists it in DUMP_ONLY.

A sequential build parses no <parallelization> (par_st stays NULL and the dump
prints parallelization=<absent>), so there the six fields of that block are
reported as not checkable instead of missing.

Usage: python3 validation/test_dump_completeness.py   (CORE binary and its
runtime environment; it changes to the repo root like test_input_parity.py)
Exit 0 iff both walks are clean; 0 with SKIP when the binary is not built.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

# $HPCOPT_BIN overrides which binary is measured, as in the other input blocks.
BIN = os.environ.get("HPCOPT_BIN", "./bin/paralleltestbed_CORE")

# problem.point[007] is the same field of the table as problem.point[000]
POINT_INDEX = re.compile(r"\[\d{3}\]")


def dump_key(F, section, name):
    """The --dump-config key of one field of tools/input_fields.py."""
    alias = F.DUMP_ALIASES.get((section, name))
    if alias is not None:
        return alias
    leaf = section.rsplit(".", 1)[-1]
    key = name[1:] if name.startswith("@") else name
    return leaf + "." + key if leaf else key


def table(F):
    """[(section, name, dump key)] for every non-section field of the grammar."""
    out = []
    for section, fields in F.FIELDS.items():
        for name, ftype, _req, _enum, _notes in fields:
            if ftype != "section":
                out.append((section, name, dump_key(F, section, name)))
    for name, _t, _req, _enum, _notes in F.POINT_OBJECT_KEYS:
        out.append(("problem.point", name, dump_key(F, "problem.point", name)))
    return out


def dump(xml_text, workdir):
    path = os.path.join(workdir, "all_fields.xml")
    with open(path, "w") as f:
        f.write(xml_text)
    p = subprocess.run([BIN, "--dump-config", path],
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return (p.returncode, p.stdout.decode("utf-8", "replace"),
            p.stderr.decode("utf-8", "replace"))


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    os.chdir(root)
    sys.path.insert(0, os.path.join(root, "tools"))
    sys.path.insert(0, os.path.join(root, "validation"))
    import input_fields as F
    import test_input_parity as tip     # ALL_FIELDS_XML: every section, one input

    if not os.access(BIN, os.X_OK):
        print("SKIP: %s not built" % BIN)
        return 0
    work = tempfile.mkdtemp(prefix="dump_completeness_")
    try:
        rc, out, err = dump(tip.ALL_FIELDS_XML, work)
        if rc == 32:
            # a sequential build refuses saCeSS with ERROR[32]: the same input
            # under the sequential method
            rc, out, err = dump(tip.ALL_FIELDS_XML.replace(
                '<method name="saCeSS">', '<method name="ScatterSearch">'), work)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    if rc == 127:
        print("SKIP: rc=127, the binary could not be loaded (missing library)")
        return 0
    if rc != 0:
        print("FAIL: the all-fields input did not dump (rc=%d)" % rc)
        for line in (out + err).splitlines()[:12]:
            print("      %s" % line)
        return 1

    printed = {}
    for line in out.splitlines():
        printed[POINT_INDEX.sub("[000]", line.split("=", 1)[0])] = line
    sequential = printed.get("parallelization") == "parallelization=<absent>"

    fail = 0
    entries = table(F)
    not_parsed = 0
    for section, name, key in entries:
        if sequential and section == "parallelization":
            not_parsed += 1
            continue
        if key not in printed:
            print("FAIL: %s field %r of tools/input_fields.py has no --dump-config "
                  "key %s, so no parity test can see it"
                  % (section or "(document)", name, key))
            fail = 1
    field_keys = set(k for _s, _n, k in entries)
    section_keys = set(p.rsplit(".", 1)[-1] for p in F.FIELDS if p)
    for key in sorted(printed):
        if key in field_keys or key in F.DUMP_ONLY or key in section_keys:
            continue
        print("FAIL: --dump-config prints %s, which is no field of "
              "tools/input_fields.py and is not listed in DUMP_ONLY" % key)
        fail = 1
    if fail:
        print("FAIL: --dump-config and tools/input_fields.py disagree")
        return 1
    print("PASS: the %d fields of tools/input_fields.py all have their --dump-config "
          "key (%d distinct)%s, and each of the %d keys printed is a field or "
          "DUMP_ONLY" % (len(entries), len(field_keys),
                         (", %d parallelization fields not parsed by this "
                          "sequential build" % not_parsed) if not_parsed else "",
                         len(printed)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
