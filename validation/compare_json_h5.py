#!/usr/bin/env python3
"""results.json against results.h5: the same information, field by field.

    usage:  compare_json_h5.py [-v] [--max-report N] <dir> [<dir> ...]

Every directory is walked for run directories -- a directory holding a
results.json, a results.h5, or both -- and the pair is compared exhaustively:
every root attribute, every /global dataset, every /worker_N attribute and
dataset, every /csv column, and the /log text.

WHY THIS EXISTS
---------------
Phase 5 added a second single-file output format next to the HDF5 one, and the
claim it makes is not "the JSON is useful" but "the JSON carries exactly what
the HDF5 carries". A claim of that shape is only worth what proves it, and
reading two writers side by side does not prove it: they are two pieces of code
that have to agree at every field forever, and the failure mode is one field
quietly drifting. So the proof is mechanical -- take the two files a real run
produced and show that neither has anything the other does not, and that the
values agree.

The comparison is driven by the FILES, not by a hard-coded list of names. A
dataset added to the HDF5 and forgotten in the JSON shows up as `only-in-h5`
without anyone editing this script; a key added to the JSON and forgotten in
the HDF5 shows up as `only-in-json`. Both sides are inventoried up front and
every item is struck off as it is compared; whatever is left over is reported.
That is what makes this a test of the two formats rather than a test of the
list of names somebody remembered to put here.

THE COMPARISON RULES
--------------------
  doubles   both sides through `%.17g` and back, then EXACT equality. The
            round-trip is the point and is what makes exactness the right rule:
            `%.17g` is what the JSON writer emits, it round-trips a double
            without loss, and the two files are written from THE SAME DOUBLES
            IN MEMORY -- the HDF5 writer stores the bits and the JSON writer
            renders them, neither recomputes anything. So a difference of even
            one ulp is not rounding, it is one of the two writers having taken
            a different value, and it has to be caught. This was a relative
            tolerance of 1e-15 (about 4.5 ulp) until task 5.5; a review had a
            deliberate 1-ulp perturbation passing under it.
  integers  by VALUE, exactly. The JSON is MORE typed than the HDF5: the five
            counting columns (N_evals, N_Call_Local_solver, N_Migration, State,
            Metaheuristic) are JSON integers, while every HDF5 CSV column is a
            double, because an HDF5 CSV group stores what csv_table_read
            produced and that is a double. `100` and `100.0` are the same
            number and are compared as such; `100` against `100.5` is not.
  strings   exactly, byte for byte after a UTF-8 decode.
  null      JSON `null` is correct opposite DBL_MAX, +-inf or NaN on the HDF5
            side, and only opposite those. /global/time_vtr is an f64 dataset
            and HDF5 spells DBL_MAX, so the HDF5 stores the raw double and the
            reader tests it the way printresults_end does; JSON has no such
            spelling and says null.

THE DOCUMENTED DIVERGENCES
--------------------------
Four places where the two writers say the same thing differently. Each is a
decision in the source, each is checked here rather than assumed, and each is
counted on its own `documented divergence` line so that it stays visible
instead of being quietly waved through:

  0. DBL_MAX, as above. /global/fx and /global/time_vtr are f64 datasets and
     HDF5 spells DBL_MAX; the JSON says null. On a sweep where most runs never
     reach VTR this is most of the divergence count, and seeing the number is
     the point.
  1. AN ABSENT STRING. `j_str_or_null` (output_json.c) writes `null` for a
     field that is absent -- the method, the local solver, the input file and
     the output directory can all be absent from a configuration -- while
     `write_str_attr` (output_hdf5.c) maps a NULL pointer to `""`, because an
     HDF5 string attribute has no null. So `null` opposite `""` is equal, and
     ONLY for a string: `null` opposite a number is still a mismatch, and so
     is `""` opposite a non-empty string.
  2. /global/x. The HDF5 writes it only when `bestx_value != NULL && dim > 0`
     (write_global_group); the JSON always emits the key and puts `null` in it.
     A null `global.x` with no /global/x dataset is equal. A `global.x` that
     carries numbers with no /global/x is a mismatch.
  3. num_workers. The JSON writes `npresent`, the number of parts that were on
     disk; the HDF5 writes `merged`, the number that were successfully opened
     and copied. They are equal on every run where every part opens, and they
     differ exactly when an HDF5 part exists and cannot be read. That is a real
     difference in what the two files claim, so it is compared and reported as
     a MISMATCH naming both counts -- not waved through as a divergence.

ABSENT IS NOT THE SAME AS EMPTY
-------------------------------
The two writers disagree about how to say "there is nothing here", and the
disagreement is deliberate on both sides:

  * the HDF5 writer creates a group only when it has something to put in it --
    no /worker_N/best when the rank never recorded an improvement (the master
    of a saCeSS run is the standing example), no /worker_N/csv/convergence when
    that rank wrote no convergence CSV, no /worker_N/log when the logfile could
    not be read;
  * the anytime record (2026-10-20) is a group with three arrays, empty on a
    rank that evaluated nothing; on a problem with nonlinear constraints the
    record is off, and then the HDF5 has no /worker_N/anytime and the JSON
    says `"anytime": null`;
  * the JSON writer always emits the key, `null` or `{}`, so that a consumer
    never has to ask whether a key exists -- with ONE exception, the COSHADE
    telemetry of task 9: `/settings` and `/reception` and the JSON keys of
    the same names exist only on a run of a method that records them, so
    that the files of a method that does not (saCeSS is the standing case)
    are what they were before the two groups existed. Neither format has
    them or both do; neither-has-them is nothing to compare rather than an
    equivalence, and one-has-them is a mismatch.

THE TWO SHAPES THAT DIFFER ON PURPOSE
-------------------------------------
Everything else in the two files is the same shape under the same name. The
settings telemetry is not, in two places, and `worker_settings` below holds
the two sides to each other rather than letting the difference pass:

  * `/settings/rows` is a 2-D (n, 15) f64 dataset; the JSON carries a list of
    15-number lists. The same numbers in the same order, compared FLAT.
  * `/settings@columns` is one comma-separated string attribute -- an HDF5
    attribute is how a dataset says what it is; the JSON carries a list of
    the 15 names, which is the natural spelling there. Compared joined.

Those are two spellings of the same fact, not two different facts, and this
script treats each one as a comparison that PASSES and counts it on a separate
`equivalences` line so that it is visible rather than hidden. What is NOT an
equivalence is a disagreement: an HDF5 /best next to a JSON `"best": null`, or
an empty JSON csv object next to an HDF5 group with columns in it, is a
mismatch and fails.

EXIT CODE
---------
1 on any mismatch, on a non-zero `only-in-json` or `only-in-h5`, or if no
comparable pair was found at all.

`only-in-json` / `only-in-h5` used to be reported without setting the exit
code. They set it now: a field that exists in one format and not the other IS
the failure this script was written to catch -- "the JSON carries exactly what
the HDF5 carries" is false the moment either count is non-zero, and a line in
the output that nothing acts on is a line nobody reads. The four documented
divergences below are the named, checked exceptions, and they are counted on
their own summary line; they never land in either bucket.
"""

import json
import math
import os
import sys

DBL_MAX = sys.float_info.max


# --------------------------------------------------------------- primitives

def g17(x):
    """A number the way the JSON writer renders it."""
    try:
        return "%.17g" % float(x)
    except (TypeError, ValueError):
        return repr(x)


def round_trip(x):
    """One double through `%.17g` and back, which is the JSON's own channel."""
    return float("%.17g" % float(x))


def is_h5_null(h):
    """The HDF5 spellings of "no value": DBL_MAX, either infinity, NaN."""
    if not isinstance(h, float):
        return False
    return math.isnan(h) or abs(h) >= DBL_MAX


def floats_equal(a, b):
    """Two doubles, through the JSON's own channel, then EXACTLY equal.

    No tolerance. The two files are written from the same doubles in memory --
    `%.17g` round-trips a double without loss, so anything the round-trip does
    to one side it does to the other. A difference that survives it is a
    difference in the value, not in the rendering, however small.
    """
    a = round_trip(a)
    b = round_trip(b)
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    return a == b


def ints_equal(i, h):
    """A JSON integer against whatever the HDF5 holds, by exact value."""
    if isinstance(h, bool):
        return int(h) == int(i)
    if isinstance(h, float):
        if math.isnan(h) or math.isinf(h):
            return False
        return h.is_integer() and int(h) == int(i)
    if isinstance(h, int):
        return int(h) == int(i)
    return False


def scalarize(v):
    """One numpy/h5py scalar as a plain python value.

    The bytes test comes FIRST: a fixed-length HDF5 string arrives as
    numpy.bytes_, which is a bytes subclass and would answer `.item()` with
    bytes anyway, but which also carries shape () and would be mistaken for a
    number by a shape-driven test.
    """
    if isinstance(v, (bytes, bytearray)):
        return bytes(v).decode("utf-8", "surrogateescape")
    if isinstance(v, str):
        return v
    if hasattr(v, "item"):
        try:
            return v.item()
        except (ValueError, TypeError):
            pass
    return v


def attr_value(v):
    """One h5py attribute as a plain python value or list."""
    if isinstance(v, (bytes, bytearray, str)):
        return scalarize(v)
    if getattr(v, "shape", ()) != ():
        return [scalarize(e) for e in v]
    return scalarize(v)


def dset_value(ds):
    """One h5py dataset as a plain python value or list."""
    raw = ds[()]
    if isinstance(raw, (bytes, bytearray, str)):
        return scalarize(raw)
    if getattr(raw, "shape", ()) != ():
        return [scalarize(e) for e in raw]
    return scalarize(raw)


# ---------------------------------------------------------- the inventories

def json_leaves(obj, path, out):
    """Every leaf of the JSON document, as a path.

    A leaf is a scalar, a list of scalars, or an EMPTY dict -- `"csv":
    {"percentage": {}}` is a statement ("this rank wrote no percentage CSV")
    and has to be struck off like any other, or it would be reported as
    only-in-json on every worker of every run.
    """
    if isinstance(obj, dict):
        if not obj:
            out.add(path)
            return
        for k in obj:
            json_leaves(obj[k], path + "." + k, out)
    elif isinstance(obj, list):
        if obj and isinstance(obj[0], dict):
            for i, v in enumerate(obj):
                json_leaves(v, "%s[%d]" % (path, i), out)
        else:
            out.add(path)
    else:
        out.add(path)


def h5_inventory(f):
    """Every object and every attribute in the file, as a path.

    `visititems` does not visit the root, so the root attributes are added by
    hand. An attribute is written `<object>@<name>`.
    """
    inv = set()
    for k in f.attrs:
        inv.add("/@" + k)

    def visit(name, obj):
        inv.add("/" + name)
        for k in obj.attrs:
            inv.add("/" + name + "@" + k)

    f.visititems(visit)
    return inv


# ------------------------------------------------------------ the comparison

class RunCompare(object):
    """One results.json / results.h5 pair."""

    def __init__(self, tag, js, f, verbose=False):
        self.tag = tag
        self.js = js
        self.f = f
        self.verbose = verbose
        self.compared = 0
        # `mismatches` is what gets PRINTED and `n_mismatch` is how many fields
        # actually differ. They are the same number everywhere except in
        # array(), which lists the first three differing elements individually
        # and the rest on one summary line -- the report is capped, the count
        # is not.
        self.n_mismatch = 0
        self.mismatches = []
        self.equivalences = []
        self.divergences = []
        self.only_json = []
        self.only_h5 = []
        self.h5_todo = h5_inventory(f)
        self.js_todo = set()
        json_leaves(js, "$", self.js_todo)

    # -- bookkeeping -------------------------------------------------------

    def take_h5(self, *paths):
        for p in paths:
            self.h5_todo.discard(p)

    def take_js(self, *paths):
        for p in paths:
            self.js_todo.discard(p)

    def note_ok(self, what, detail):
        self.compared += 1
        if self.verbose:
            print("    ok  : %s: %s  [%s]" % (self.tag, what, detail))

    def note_bad(self, what, detail):
        self.compared += 1
        self.n_mismatch += 1
        self.mismatches.append("%s: %s: %s" % (self.tag, what, detail))

    def note_equiv(self, what, detail):
        self.compared += 1
        self.equivalences.append("%s: %s: %s" % (self.tag, what, detail))
        if self.verbose:
            print("    equ : %s: %s  [%s]" % (self.tag, what, detail))

    def note_div(self, what, detail):
        self.compared += 1
        self.divergences.append("%s: %s: %s" % (self.tag, what, detail))
        if self.verbose:
            print("    div : %s: %s  [%s]" % (self.tag, what, detail))

    # -- the value tests ---------------------------------------------------

    def _equal(self, jv, hv):
        """(status, detail), status in {"ok", "div", "bad"}."""
        if jv is None:
            if is_h5_null(hv):
                # The oldest of the three: /global/time_vtr and /global/fx are
                # f64 datasets, HDF5 can spell DBL_MAX and JSON cannot. Counted
                # rather than waved through, because "18 of the 24 runs never
                # reached VTR" is worth seeing in the output.
                return "div", "null <-> %s" % g17(hv)
            # Divergence 1: an absent string is null in the JSON and "" in the
            # HDF5, because write_str_attr has no null to write. A string and
            # only a string: null opposite a NUMBER is still a mismatch.
            if isinstance(hv, str) and hv == "":
                return "div", 'null <-> "" (an absent string)'
            return "bad", "JSON null, HDF5 %r" % (hv,)
        if isinstance(jv, str):
            if not isinstance(hv, str):
                return "bad", "JSON string %r, HDF5 %r" % (jv, hv)
            return ("ok" if jv == hv else "bad"), "%r vs %r" % (jv, hv)
        if isinstance(jv, bool):
            return (("ok" if ints_equal(int(jv), hv) else "bad"),
                    "%r vs %r" % (jv, hv))
        if isinstance(jv, int):
            if isinstance(hv, str) or hv is None:
                return "bad", "JSON int %d, HDF5 %r" % (jv, hv)
            return ("ok" if ints_equal(jv, hv) else "bad"), \
                   "%d vs %s" % (jv, g17(hv))
        if isinstance(jv, float):
            if isinstance(hv, str) or hv is None:
                return "bad", "JSON double %s, HDF5 %r" % (g17(jv), hv)
            return ("ok" if floats_equal(jv, hv) else "bad"), \
                   "%s vs %s" % (g17(jv), g17(hv))
        return "bad", "unsupported JSON type %s" % type(jv).__name__

    def value(self, what, jpath, jv, hpath, hv, note=None):
        self.take_js(jpath)
        self.take_h5(hpath)
        status, detail = self._equal(jv, hv)
        if note and status == "bad":
            detail = detail + "; " + note
        {"ok": self.note_ok, "div": self.note_div,
         "bad": self.note_bad}[status](what, detail)

    def array(self, what, jpath, jv, hpath, hv):
        """A JSON list against an HDF5 1-D dataset, element by element.

        EVERY element is compared and every differing element is COUNTED. Only
        the first three are listed individually; the rest are summarised on one
        `and N more elements differ` line, because a convergence curve that has
        drifted differs in thousands of places and a report that prints them
        all is a report nobody reads. The cap is on the report and not on the
        count: `M mismatches` in the summary is the number of fields that
        differ, not the number of lines printed about them.
        """
        self.take_js(jpath)
        self.take_h5(hpath)
        if not isinstance(jv, list):
            self.note_bad(what, "JSON side is %s, not a list"
                          % type(jv).__name__)
            return
        if not isinstance(hv, list):
            hv = [hv]
        if len(jv) != len(hv):
            self.note_bad(what, "length %d in the JSON, %d in the HDF5"
                          % (len(jv), len(hv)))
            return
        self.note_ok(what + " (length)", "%d values" % len(jv))
        bad = 0
        for i, (a, b) in enumerate(zip(jv, hv)):
            status, detail = self._equal(a, b)
            if status == "ok":
                self.compared += 1
            elif status == "div":
                self.note_div("%s[%d]" % (what, i), detail)
            else:
                bad += 1
                if bad <= 3:
                    self.note_bad("%s[%d]" % (what, i), detail)
                else:
                    # Counted, not listed. note_bad would add a line per
                    # element; this keeps the count honest without the lines.
                    self.compared += 1
                    self.n_mismatch += 1
        if bad > 3:
            self.mismatches.append("%s: %s: and %d more elements differ"
                                   % (self.tag, what, bad - 3))
        if not bad and self.verbose:
            print("    ok  : %s: %s: %d values agree" % (self.tag, what, len(jv)))

    # -- the walk ----------------------------------------------------------

    def run(self):
        self.root_block()
        self.global_block()
        self.worker_blocks()
        self.leftovers()
        return self

    def root_block(self):
        f, js = self.f, self.js
        attrs = dict((k, attr_value(v)) for k, v in f.attrs.items())

        # The bucket is named after the file that HAS the field, not after the
        # file that is missing it: the JSON carries `format` and the HDF5 root
        # attribute is gone, so this is only-in-JSON. It used to go to only_h5
        # -- and, because the JSON leaf was never struck off, leftovers() then
        # reported the same fact a second time under only_json. One fact, two
        # lines, one of them in the wrong bucket.
        if "format" in attrs:
            self.value("root.format", "$.format", js.get("format"),
                       "/@format", attrs.pop("format"))
        else:
            self.take_js("$.format")
            self.only_json.append("%s: the JSON has `format` and the HDF5 root "
                                  "attribute is missing" % self.tag)
        # Divergence 3, and the one that is NOT waved through: the JSON counts
        # the parts that were PRESENT (npresent, jsonout_merge) and the HDF5
        # counts the parts it actually MERGED (merged, h5out_merge). They agree
        # unless an HDF5 part existed and could not be opened, and when they do
        # not agree the two files are making different claims about the run.
        if "num_workers" in attrs:
            self.value("root.num_workers", "$.num_workers",
                       js.get("num_workers"), "/@num_workers",
                       attrs.pop("num_workers"),
                       note="the JSON counts the parts present and the HDF5 "
                            "counts the parts merged; an HDF5 part exists that "
                            "could not be opened")
        else:
            # Same bucket correction as `format` above.
            self.take_js("$.num_workers")
            self.only_json.append("%s: the JSON has `num_workers` and the HDF5 "
                                  "root attribute is missing" % self.tag)

        run = js.get("run")
        if not isinstance(run, dict):
            self.note_bad("run", "the JSON has no `run` object")
            run = {}
        # The HDF5 root attribute set IS the run block: every remaining root
        # attribute has to be a field of it, and every field of it a root
        # attribute. Driven by the file, so a field added to one and not the
        # other is reported without this script being edited.
        for name in sorted(attrs):
            if name in run:
                self.value("run.%s" % name, "$.run." + name, run[name],
                           "/@" + name, attrs[name])
            else:
                self.take_h5("/@" + name)
                self.only_h5.append("%s: root attribute %s has no `run.%s` in "
                                    "the JSON" % (self.tag, name, name))
        for name in sorted(run):
            if name not in attrs:
                self.take_js("$.run." + name)
                self.only_json.append("%s: run.%s has no root attribute in the "
                                      "HDF5" % (self.tag, name))

    def global_block(self):
        f = self.f
        glob = self.js.get("global")
        if not isinstance(glob, dict):
            glob = {}
        if "global" not in f:
            if not glob:
                self.note_equiv("global", "absent in both formats")
            else:
                self.note_bad("global", "the JSON has a `global` block and the "
                              "HDF5 has no /global group")
            return
        self.take_h5("/global")
        g = f["global"]
        for name in sorted(g):
            hpath = "/global/" + name
            self.take_h5(hpath)
            if name not in glob:
                self.only_h5.append("%s: /global/%s has no `global.%s` in the "
                                    "JSON" % (self.tag, name, name))
                continue
            hv = dset_value(g[name])
            jv = glob[name]
            jpath = "$.global." + name
            if isinstance(hv, list) or isinstance(jv, list):
                self.array("global.%s" % name, jpath, jv, hpath, hv)
            else:
                self.value("global.%s" % name, jpath, jv, hpath, hv)
        for name in sorted(glob):
            if name in g:
                continue
            self.take_js("$.global." + name)
            # Divergence 2: /global/x is written only when bestx_value is there
            # and dim > 0, while the JSON always emits the key and puts null in
            # it. A null with no dataset is the same fact twice. A key that
            # carries VALUES with no dataset is not, and falls through.
            if glob[name] is None:
                self.note_div("global.%s" % name,
                              "null in the JSON <-> no /global/%s in the HDF5"
                              % name)
            else:
                self.only_json.append("%s: global.%s carries a value and there "
                                      "is no /global/%s in the HDF5"
                                      % (self.tag, name, name))
        for k in g.attrs:
            self.take_h5("/global@" + k)
            self.only_h5.append("%s: /global carries an attribute %s that the "
                                "JSON has nowhere" % (self.tag, k))

    def worker_blocks(self):
        h5 = self.f
        workers = self.js.get("workers")
        if not isinstance(workers, list):
            self.note_bad("workers", "the JSON has no `workers` array")
            workers = []
        by_idp = {}
        for i, w in enumerate(workers):
            if isinstance(w, dict):
                by_idp[w.get("idp")] = (i, w)

        groups = {}
        for name in h5:
            if not name.startswith("worker_"):
                continue
            grp = h5[name]
            idp = scalarize(grp.attrs["idp"]) if "idp" in grp.attrs \
                else int(name.split("_", 1)[1])
            groups[idp] = (name, grp)

        for idp in sorted(set(list(groups) + list(by_idp)),
                          key=lambda v: (v is None, v)):
            if idp not in groups:
                i, _w = by_idp[idp]
                self.only_json.append("%s: workers[%d] (idp %r) has no "
                                      "/worker_%r group" % (self.tag, i, idp, idp))
                continue
            name, grp = groups[idp]
            if idp not in by_idp:
                self.take_h5("/" + name)
                self.only_h5.append("%s: /%s has no entry in the JSON `workers` "
                                    "array" % (self.tag, name))
                continue
            i, w = by_idp[idp]
            self.worker(name, grp, "$.workers[%d]" % i, w)

    def worker(self, name, grp, jbase, w):
        base = "/" + name
        self.take_h5(base)
        tag = name

        attrs = dict((k, attr_value(v)) for k, v in grp.attrs.items())
        # idp and is_master are top level in the JSON part; the rest of the
        # worker attributes are its `run` object, the per-rank echo of the
        # root one.
        for key in ("idp", "is_master"):
            if key in attrs:
                self.value("%s.%s" % (tag, key), jbase + "." + key, w.get(key),
                           base + "@" + key, attrs.pop(key))
        wrun = w.get("run")
        if not isinstance(wrun, dict):
            wrun = {}
        for k in sorted(attrs):
            if k in wrun:
                self.value("%s.run.%s" % (tag, k), jbase + ".run." + k, wrun[k],
                           base + "@" + k, attrs[k])
            else:
                self.take_h5(base + "@" + k)
                self.only_h5.append("%s: /%s attribute %s has no counterpart in "
                                    "the JSON" % (self.tag, name, k))
        for k in sorted(wrun):
            if k not in attrs:
                self.take_js(jbase + ".run." + k)
                self.only_json.append("%s: workers[].run.%s has no attribute on "
                                      "/%s" % (self.tag, k, name))

        self.worker_group(tag, grp, base, "convergence",
                          jbase, w.get("convergence"),
                          ("time", "fx", "n_eval"))
        self.worker_group(tag, grp, base, "best", jbase, w.get("best"),
                          ("fx", "time", "n_eval", "x"))
        # The anytime record (src/output/anytime.c): /anytime/{time,n_eval,fx}
        # against workers[].anytime, array by array. Only when either side has
        # it: a pair written before the record existed has neither, which is
        # nothing to compare. No group next to a JSON null is the record
        # switched off (nonlinear constraints) -- one fact spelled twice, which
        # worker_group counts as an equivalence; rows on one side only fail.
        if "anytime" in grp or "anytime" in w:
            self.worker_group(tag, grp, base, "anytime", jbase, w.get("anytime"),
                              ("time", "n_eval", "fx"))
        # ABSENT IN BOTH IS NOT AN EQUIVALENCE, it is nothing at all: the
        # telemetry groups exist only on a run of a method that records them,
        # and a saCeSS pair that has neither has nothing to compare and
        # nothing to strike off. Noting it would put two lines per worker on
        # the equivalences count of every run that never had the feature.
        # Either side alone IS something, and falls into the handlers.
        if "settings" in grp or w.get("settings") is not None:
            self.worker_settings(tag, grp, base, jbase, w.get("settings"))
        if "reception" in grp or w.get("reception") is not None:
            self.worker_group(tag, grp, base, "reception", jbase,
                              w.get("reception"),
                              ("lineage", "worst", "discard", "sent"))
        self.worker_csv(tag, grp, base, jbase, w.get("csv"))
        self.worker_log(tag, grp, base, jbase, w)

    def worker_group(self, tag, grp, base, gname, jbase, jobj, keys):
        """/worker_N/<gname> against the JSON object of the same name.

        `best` is the documented absent/empty pair: the HDF5 writes no /best
        for a rank that never recorded an improvement, the JSON writes
        {"fx": null, "time": null, "n_eval": null, "x": null}. Those are one
        fact spelled twice. A /best that EXISTS next to a null JSON best is
        not -- it falls through to the value tests below and fails there,
        which is what it should do.
        """
        jpath = jbase + "." + gname
        if not isinstance(jobj, dict):
            jobj = {}

        def json_says_nothing():
            if not jobj:
                return True
            for k in keys:
                v = jobj.get(k)
                if v is None:
                    continue
                if isinstance(v, list) and not v:
                    continue
                return False
            return True

        if gname not in grp:
            if json_says_nothing():
                self.take_js(*[jpath + "." + k for k in keys])
                self.take_js(jpath)
                self.note_equiv("%s.%s" % (tag, gname),
                                "no HDF5 group <-> the JSON says nothing")
            else:
                self.note_bad("%s.%s" % (tag, gname),
                              "the JSON carries values and the HDF5 has no %s%s"
                              % (base, "/" + gname))
            return

        sub = grp[gname]
        self.take_h5(base + "/" + gname)
        for k in sorted(sub):
            hpath = base + "/" + gname + "/" + k
            self.take_h5(hpath)
            if k not in jobj:
                self.only_h5.append("%s: %s has no counterpart in the JSON"
                                    % (self.tag, hpath))
                continue
            hv = dset_value(sub[k])
            jv = jobj[k]
            what = "%s.%s.%s" % (tag, gname, k)
            if isinstance(hv, list) or isinstance(jv, list):
                self.array(what, jpath + "." + k, jv, hpath, hv)
            else:
                self.value(what, jpath + "." + k, jv, hpath, hv)
        for k in sorted(jobj):
            if k in sub:
                continue
            jv = jobj[k]
            what = "%s.%s.%s" % (tag, gname, k)
            # /best/x is the second documented absent/empty pair: a rank can
            # record an improvement that carries no vector.
            if jv is None or (isinstance(jv, list) and not jv):
                self.take_js(jpath + "." + k)
                self.note_equiv(what, "no HDF5 dataset <-> JSON null")
            else:
                self.take_js(jpath + "." + k)
                self.only_json.append("%s: %s.%s carries values and %s/%s/%s is "
                                      "not in the HDF5"
                                      % (self.tag, jpath, k, base, gname, k))
        for k in sub.attrs:
            self.take_h5(base + "/" + gname + "@" + k)
            self.only_h5.append("%s: %s/%s carries an attribute %s the JSON has "
                                "nowhere" % (self.tag, base, gname, k))

    def worker_settings(self, tag, grp, base, jbase, jset):
        """/worker_N/settings against the JSON `settings` object.

        `reception` needs nothing of its own -- four scalar int datasets
        against four JSON ints is what worker_group already does -- but
        `settings` is the only place in either format where the shapes are
        not the same shape, and both differences are deliberate:

          * `rows` is a 2-D (n, 15) f64 dataset in the HDF5 and a list of
            15-number lists in the JSON. The same numbers in the same order,
            so they are compared FLAT, value by value, exactly like any other
            array. A row count or a column count that has drifted shows up as
            a length mismatch.
          * `columns` is ONE comma-separated string attribute in the HDF5 --
            an HDF5 attribute is how a dataset says what it is, and a
            15-element variable-length string attribute to carry 15 short
            names is not worth the complexity -- and a list of 15 strings in
            the JSON, where a list is the natural spelling. They are held to
            each other by joining the JSON list with commas: the two sides
            must name the same columns in the same order.

        Only a method that records this telemetry has any: a saCeSS run has
        no /settings and no `settings` key, and the caller does not even
        reach here for that pair -- absent in BOTH formats is nothing to
        compare, not an absent/empty equivalence. Absent in ONE is a
        mismatch, and lands below.
        """
        jpath = jbase + ".settings"
        has_h5 = "settings" in grp
        has_js = isinstance(jset, dict) and bool(jset)
        if not has_h5 and not has_js:
            # Reached only with a `settings` key that is there and says
            # nothing -- null, or {}. The caller filters out the case where
            # neither side has anything.
            self.take_js(jpath)
            self.note_bad("%s.settings" % tag,
                          "the JSON has a settings key that carries nothing "
                          "and the HDF5 has no %s/settings" % base)
            return
        if not has_h5:
            self.take_js(jpath + ".rows", jpath + ".columns", jpath)
            self.note_bad("%s.settings" % tag,
                          "the JSON carries settings and the HDF5 has no "
                          "%s/settings" % base)
            return
        sub = grp["settings"]
        self.take_h5(base + "/settings")
        if not has_js:
            self.take_h5(base + "/settings/rows", base + "/settings@columns")
            for k in sub:
                self.take_h5(base + "/settings/" + k)
            for k in sub.attrs:
                self.take_h5(base + "/settings@" + k)
            self.note_bad("%s.settings" % tag,
                          "%s/settings exists and the JSON says nothing" % base)
            return

        # columns: one string against a list of names
        hcols = scalarize(sub.attrs["columns"]) if "columns" in sub.attrs else None
        self.take_h5(base + "/settings@columns")
        self.take_js(jpath + ".columns")
        jcols = jset.get("columns")
        if hcols is None:
            self.note_bad("%s.settings.columns" % tag,
                          "the JSON names the columns and the HDF5 attribute "
                          "is missing")
        elif not isinstance(jcols, list) or not all(isinstance(c, str) for c in jcols):
            self.note_bad("%s.settings.columns" % tag,
                          "the JSON side is not a list of names: %r" % (jcols,))
        elif ",".join(jcols) == hcols:
            self.note_ok("%s.settings.columns" % tag,
                         "%d names agree" % len(jcols))
        else:
            self.note_bad("%s.settings.columns" % tag,
                          "%r vs %r" % (",".join(jcols), hcols))
        ncol = len(jcols) if isinstance(jcols, list) else 0

        # rows: the 2-D dataset flat against the list of lists flat
        hrows = sub["rows"] if "rows" in sub else None
        jrows = jset.get("rows")
        if hrows is None:
            self.take_js(jpath + ".rows")
            self.note_bad("%s.settings.rows" % tag,
                          "the JSON carries rows and %s/settings/rows is not in "
                          "the HDF5" % base)
        else:
            shape = tuple(hrows.shape)
            if len(shape) != 2 or (ncol and shape[1] != ncol):
                self.take_h5(base + "/settings/rows")
                self.take_js(jpath + ".rows")
                self.note_bad("%s.settings.rows" % tag,
                              "the HDF5 dataset is %r, not (n, %d)" % (shape, ncol))
            elif not isinstance(jrows, list) or \
                    not all(isinstance(r, list) for r in jrows):
                self.take_h5(base + "/settings/rows")
                self.take_js(jpath + ".rows")
                self.note_bad("%s.settings.rows" % tag,
                              "the JSON side is not a list of rows")
            else:
                flat_h = [scalarize(v) for v in hrows[()].reshape(-1)]
                flat_j = [v for row in jrows for v in row]
                self.array("%s.settings.rows" % tag, jpath + ".rows", flat_j,
                           base + "/settings/rows", flat_h)

        # anything else either side grew, reported rather than skipped
        for k in sorted(sub):
            if k == "rows":
                continue
            self.take_h5(base + "/settings/" + k)
            self.only_h5.append("%s: %s/settings/%s has no counterpart in the "
                                "JSON" % (self.tag, base, k))
        for k in sub.attrs:
            if k == "columns":
                continue
            self.take_h5(base + "/settings@" + k)
            self.only_h5.append("%s: %s/settings carries an attribute %s the "
                                "JSON has nowhere" % (self.tag, base, k))
        for k in sorted(jset):
            if k in ("rows", "columns"):
                continue
            self.take_js(jpath + "." + k)
            self.only_json.append("%s: %s.%s has no counterpart in the HDF5"
                                  % (self.tag, jpath, k))

    def worker_csv(self, tag, grp, base, jbase, jcsv):
        """/worker_N/csv/<file>/<column> against csv.<file>.<column>.

        An absent HDF5 group is how "that CSV was not there" is spelled; an
        empty JSON object is the same sentence. A group WITH columns next to an
        empty JSON object is a mismatch, and so is the reverse.
        """
        jpath = jbase + ".csv"
        if not isinstance(jcsv, dict):
            jcsv = {}
        hcsv = grp["csv"] if "csv" in grp else None
        if hcsv is not None:
            self.take_h5(base + "/csv")

        names = set(jcsv)
        if hcsv is not None:
            names |= set(hcsv)
        for fname in sorted(names):
            fjson = jcsv.get(fname)
            hgrp = hcsv[fname] if (hcsv is not None and fname in hcsv) else None
            what = "%s.csv.%s" % (tag, fname)
            fjpath = jpath + "." + fname
            if hgrp is None:
                # {} is how the JSON says "that CSV was not there"; null would
                # be the same sentence and is accepted as such rather than
                # reported twice, once here and once out of the leftovers.
                if fjson is None or (isinstance(fjson, dict) and not fjson):
                    self.take_js(fjpath)
                    self.note_equiv(what, "no HDF5 group <-> %s in the JSON"
                                    % ("null" if fjson is None else "{}"))
                else:
                    self.note_bad(what, "the JSON has %d column(s) and the HDF5 "
                                  "has no %s/csv/%s"
                                  % (len(fjson), base, fname))
                continue
            self.take_h5(base + "/csv/" + fname)
            for k in hgrp.attrs:
                self.take_h5(base + "/csv/" + fname + "@" + k)
                self.only_h5.append("%s: %s/csv/%s carries an attribute %s"
                                    % (self.tag, base, fname, k))
            if not isinstance(fjson, dict) or not fjson:
                self.take_js(fjpath)
                self.note_bad(what, "the HDF5 has %d column(s) (%s) and the "
                              "JSON side is %r"
                              % (len(hgrp), ", ".join(sorted(hgrp)), fjson))
                for col in hgrp:
                    self.take_h5(base + "/csv/" + fname + "/" + col)
                continue
            for col in sorted(hgrp):
                hpath = base + "/csv/" + fname + "/" + col
                self.take_h5(hpath)
                if col not in fjson:
                    self.only_h5.append("%s: %s has no column %s in the JSON"
                                        % (self.tag, hpath, col))
                    continue
                self.array("%s.%s" % (what, col), fjpath + "." + col,
                           fjson[col], hpath, dset_value(hgrp[col]))
            for col in sorted(fjson):
                if col not in hgrp:
                    self.take_js(fjpath + "." + col)
                    self.only_json.append("%s: %s.%s has no dataset %s/csv/%s/%s"
                                          % (self.tag, fjpath, col, base,
                                             fname, col))

    def worker_log(self, tag, grp, base, jbase, w):
        jpath = jbase + ".log"
        jv = w.get("log")
        if "log" not in grp:
            if jv is None:
                self.take_js(jpath)
                self.note_equiv("%s.log" % tag,
                                "no HDF5 dataset <-> null in the JSON")
            else:
                self.take_js(jpath)
                self.note_bad("%s.log" % tag,
                              "the JSON carries %d characters of log and the "
                              "HDF5 has no %s/log" % (len(jv), base))
            return
        self.value("%s.log" % tag, jpath, jv, base + "/log",
                   dset_value(grp["log"]))

    def leftovers(self):
        for p in sorted(self.h5_todo):
            self.only_h5.append("%s: %s was never compared (no JSON "
                                "counterpart)" % (self.tag, p))
        for p in sorted(self.js_todo):
            self.only_json.append("%s: %s was never compared (no HDF5 "
                                  "counterpart)" % (self.tag, p))


# ----------------------------------------------------------------- the driver

class Totals(object):
    def __init__(self):
        self.pairs = 0
        self.compared = 0
        # See RunCompare.__init__: n_mismatch counts fields, mismatches holds
        # the lines printed about them, and array() prints fewer lines than it
        # counts.
        self.n_mismatch = 0
        self.mismatches = []
        self.equivalences = 0
        self.divergences = 0
        self.only_json = []
        self.only_h5 = []


def compare_dir(d, totals, verbose=False):
    import h5py

    tag = os.path.basename(os.path.dirname(d)) + "/" + os.path.basename(d)
    jpath = os.path.join(d, "results.json")
    hpath = os.path.join(d, "results.h5")
    if not os.path.isfile(jpath):
        totals.n_mismatch += 1
        totals.mismatches.append("%s: results.h5 without a results.json" % tag)
        print("FAIL: %s: results.h5 without a results.json" % tag)
        return
    if not os.path.isfile(hpath):
        totals.n_mismatch += 1
        totals.mismatches.append("%s: results.json without a results.h5" % tag)
        print("FAIL: %s: results.json without a results.h5" % tag)
        return

    with open(jpath, "rb") as fh:
        raw = fh.read()
    try:
        js = json.loads(raw.decode("utf-8"))
    except Exception as exc:                                   # noqa: BLE001
        totals.n_mismatch += 1
        totals.mismatches.append("%s: results.json does not parse (%s)"
                                 % (tag, exc))
        print("FAIL: %s: results.json does not parse (%s)" % (tag, exc))
        return

    with h5py.File(hpath, "r") as f:
        cmp_ = RunCompare(tag, js, f, verbose=verbose).run()

    totals.pairs += 1
    totals.compared += cmp_.compared
    totals.n_mismatch += cmp_.n_mismatch
    totals.mismatches.extend(cmp_.mismatches)
    totals.equivalences += len(cmp_.equivalences)
    totals.divergences += len(cmp_.divergences)
    totals.only_json.extend(cmp_.only_json)
    totals.only_h5.extend(cmp_.only_h5)

    # only-in-json / only-in-h5 make the pair FAIL, like a mismatch: a field
    # that is in one format and not the other is the failure this script exists
    # to catch. The documented divergences are the named exceptions and are on
    # their own line.
    bad = cmp_.n_mismatch or cmp_.only_json or cmp_.only_h5
    print("%s: %s: %d compared / %d mismatches "
          "(%d only-in-json, %d only-in-h5, %d equivalences, %d divergences)"
          % ("FAIL" if bad else "ok  ",
             tag, cmp_.compared, cmp_.n_mismatch,
             len(cmp_.only_json), len(cmp_.only_h5),
             len(cmp_.equivalences), len(cmp_.divergences)))


def find_run_dirs(root):
    if os.path.isfile(os.path.join(root, "results.json")) \
            or os.path.isfile(os.path.join(root, "results.h5")):
        return [root]
    out = []
    for dirpath, _dirnames, filenames in os.walk(root):
        if "results.json" in filenames or "results.h5" in filenames:
            out.append(dirpath)
    out.sort()
    return out


def compare_all(roots, verbose=False, max_report=40):
    totals = Totals()
    dirs = []
    for root in roots:
        dirs.extend(find_run_dirs(root))
    if not dirs:
        print("FAIL: no results.json / results.h5 pair under %s"
              % ", ".join(roots))
        return 1, totals

    for d in dirs:
        compare_dir(d, totals, verbose=verbose)

    print()
    for line in totals.mismatches[:max_report]:
        print("MISMATCH: " + line)
    if len(totals.mismatches) > max_report:
        print("MISMATCH: ... and %d more"
              % (len(totals.mismatches) - max_report))
    for line in totals.only_json[:max_report]:
        print("only-in-json: " + line)
    for line in totals.only_h5[:max_report]:
        print("only-in-h5:   " + line)

    print("compare_json_h5: %d results.json/results.h5 pair(s)" % totals.pairs)
    print("  %d compared / %d mismatches"
          % (totals.compared, totals.n_mismatch))
    print("  %d only-in-json / %d only-in-h5"
          % (len(totals.only_json), len(totals.only_h5)))
    print("  %d documented absent/empty equivalence(s)" % totals.equivalences)
    print("  %d documented divergence(s) "
          "(DBL_MAX <-> null, absent string <-> \"\", global.x)"
          % totals.divergences)
    # The two structural counts set the exit code as of task 5.5. The
    # divergence and equivalence lines never do: those are the four named,
    # tested exceptions, and they are printed so that "0 mismatches" cannot be
    # reached by quietly reclassifying a real difference as one of them.
    return (1 if (totals.n_mismatch or totals.only_json or totals.only_h5)
            else 0), totals


def main(argv):
    verbose = False
    max_report = 40
    roots = []
    i = 1
    while i < len(argv):
        a = argv[i]
        if a in ("-v", "--verbose"):
            verbose = True
        elif a == "--max-report":
            i += 1
            max_report = int(argv[i])
        elif a in ("-h", "--help"):
            print(__doc__)
            return 0
        else:
            roots.append(a)
        i += 1
    if not roots:
        print("usage: compare_json_h5.py [-v] [--max-report N] <dir> [<dir> ...]")
        return 2
    rc, _totals = compare_all(roots, verbose=verbose, max_report=max_report)
    return rc


if __name__ == "__main__":
    sys.exit(main(sys.argv))
