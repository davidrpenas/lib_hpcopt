#!/usr/bin/env python3
"""The comparator, tested against a pair built by hand.

    usage:  python3 test_compare_json_h5.py

compare_json_h5.py is the thing that PROVES results.json and results.h5 carry
the same information, so the question it cannot answer about itself is whether
it would notice if they did not. A comparator that returns "0 mismatches" for
every input is green on every run and worth nothing.

So the fixture here is not a run: it is a tiny HDF5 file written with h5py and
its JSON twin, written from ONE python document so that the two files are the
same information by construction, and then mutated one field at a time. Each
case says what the comparator has to answer, and the required one is the RED
case of the plan -- a twin with a single deliberate mismatch, which must come
back with exactly one mismatch and exit code 1 (checked by actually running the
script as a subprocess, because "exit 1" is a property of the program and not
of a function it happens to contain).

The fixture deliberately contains, in miniature, every shape the real files
have: a DBL_MAX that is null on the JSON side, an ABSENT STRING that is null in
the JSON and "" in the HDF5, a `global.x` that is null in the JSON with no
/global/x dataset at all, a rank whose curve is empty and whose best is null
with no /best group in the HDF5 (the master of a saCeSS run), CSVs that are
absent on one rank and present on another, integer columns that are integers in
the JSON and doubles in the HDF5, an empty CSV with columns but no rows, and a
logfile with a quote, a backslash, a tab and two- and three-byte UTF-8 in it.
"""

import io
import json
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import compare_json_h5 as C                                    # noqa: E402

DBL_MAX = sys.float_info.max

FAILS = []
CHECKS = []


def ok(cond, what):
    CHECKS.append(what)
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        FAILS.append(what)


# --------------------------------------------------------------- the fixture

WORKER_RUN_KEYS = ("benchmark_type", "dim", "VTR", "VTR_default",
                   "max_eval", "maxtime", "n_run")

LOGTEXT = ('rank said "hi" and used a \\ backslash\n'
           '\ttabbed line\n'
           'utf-8: ñ €\n')


def base_doc():
    """The one document both files are written from."""
    run = {
        "benchmark_type": 'a "quoted" bench',
        "dim": 3,
        "VTR": None,                       # DBL_MAX on the HDF5 side
        "VTR_default": -1e10,
        "max_eval": 1000000.0,
        "maxtime": 10.0,
        "n_run": 1,
        "seed": 7,
        "method": "saCeSS",
        # An ABSENT local solver: null in the JSON (j_str_or_null), "" in the
        # HDF5 (write_str_attr maps NULL to ""). In the untouched twin, so the
        # divergence is exercised by the green case and not only by a mutation.
        "local_solver": None,
        "input_file": "tiny.xml",
        "output_dir": "tiny_out",
        "nproc": 2,
        "log_scale": 1,
        "translation": 0,
    }
    wrun = dict((k, run[k]) for k in WORKER_RUN_KEYS)
    return {
        "format": "hpcopt-results/1",
        "run": run,
        "global": {
            "fx": 5.0,
            "x": [1.5, -2.5, 3.5],
            "n_eval": 300,
            "time": 3.0,
            "time_vtr": None,              # DBL_MAX on the HDF5 side
            "iterations": 12.0,
            "totaltime": 3.0,
            "fail_evals": 0,
        },
        "num_workers": 2,
        "workers": [
            {
                # the master: no curve, no best, no convergence CSV
                "idp": 0,
                "is_master": 1,
                "run": dict(wrun),
                "convergence": {"time": [], "fx": [], "n_eval": []},
                "best": {"fx": None, "time": None, "n_eval": None, "x": None},
                # the master evaluates nothing: an empty record, not an absent one
                "anytime": {"time": [], "n_eval": [], "fx": []},
                "csv": {
                    "convergence": {},
                    "gantt": {"Time": [0.5, 1.5], "State": [1, 1]},
                    "hyper_gantt": {"Time": [], "Metaheuristic": []},
                    "percentage": {"Time": [0.5], "BestFx": [10.0],
                                   "Percentage": [50.0]},
                },
                "log": None,
            },
            {
                "idp": 1,
                "is_master": 0,
                "run": dict(wrun),
                "convergence": {"time": [1.0, 3.0], "fx": [10.0, 5.0],
                                "n_eval": [100, 300]},
                "best": {"fx": 5.0, "time": 3.0, "n_eval": 300,
                         "x": [1.5, -2.5, 3.5]},
                "anytime": {"time": [0.25, 2.5], "n_eval": [7, 290],
                            "fx": [11.0, 5.0]},
                "csv": {
                    # SIX rows, not two: array() lists the first three
                    # differing elements individually and counts the rest, and
                    # a column with two rows cannot tell the report cap from
                    # the count.
                    "convergence": {
                        "Time": [0.5, 1.5, 2.5, 3.5, 4.5, 5.5],
                        "BestFx": [10.0, 9.0, 8.0, 7.0, 6.0, 5.0],
                        "N_evals": [100, 140, 180, 220, 260, 300],
                        "N_Call_Local_solver": [1, 1, 1, 2, 2, 2],
                        "N_Migration": [0, 0, 1, 1, 1, 1],
                    },
                    "gantt": {"Time": [0.25, 1.75], "State": [1, 2]},
                    "hyper_gantt": {"Time": [], "Metaheuristic": []},
                    "percentage": {},
                },
                "log": LOGTEXT,
            },
        ],
    }


# The HDF5 writer's types, by field name: everything a CSV column holds is a
# double (csv_table_read produces doubles and the writer stores what it got),
# the three counters are long, and the flags are int.
I64 = ("seed", "n_eval", "fail_evals")
I32 = ("dim", "n_run", "nproc", "log_scale", "translation", "num_workers",
       "idp", "is_master")
# The string-valued run fields. write_str_attr maps a NULL pointer to "", so an
# absent one is "" here and null in the JSON.
STR = ("benchmark_type", "method", "local_solver", "input_file", "output_dir")


def _num(v):
    return DBL_MAX if v is None else float(v)


def write_h5(path, doc):
    import h5py
    import numpy as np

    with h5py.File(path, "w") as f:
        f.attrs["format"] = np.bytes_(doc["format"].encode("utf-8"))
        f.attrs["num_workers"] = np.int32(doc["num_workers"])
        for k, v in doc["run"].items():
            if k in STR:
                f.attrs[k] = np.bytes_(("" if v is None else v)
                                       .encode("utf-8"))
            elif k in I64:
                f.attrs[k] = np.int64(v)
            elif k in I32:
                f.attrs[k] = np.int32(v)
            else:
                f.attrs[k] = np.float64(_num(v))

        g = f.create_group("global")
        for k, v in doc["global"].items():
            if k == "x":
                # written only when bestx_value is there and dim > 0
                if v is not None:
                    g.create_dataset("x", data=np.array(v, dtype="f8"))
            elif k in I64:
                g.create_dataset(k, data=np.int64(v))
            else:
                g.create_dataset(k, data=np.float64(_num(v)))

        for w in doc["workers"]:
            grp = f.create_group("worker_%d" % w["idp"])
            grp.attrs["idp"] = np.int32(w["idp"])
            grp.attrs["is_master"] = np.int32(w["is_master"])
            for k in WORKER_RUN_KEYS:
                v = w["run"][k]
                if k in STR:
                    grp.attrs[k] = np.bytes_(("" if v is None else v)
                                             .encode("utf-8"))
                elif k in I32:
                    grp.attrs[k] = np.int32(v)
                else:
                    grp.attrs[k] = np.float64(_num(v))

            # /convergence always exists, possibly with no rows
            cg = grp.create_group("convergence")
            conv = w["convergence"]
            cg.create_dataset("time", data=np.array(conv["time"], dtype="f8"))
            cg.create_dataset("fx", data=np.array(conv["fx"], dtype="f8"))
            cg.create_dataset("n_eval",
                              data=np.array(conv["n_eval"], dtype="i8"))

            # /best only when the rank recorded an improvement
            b = w["best"]
            if b["fx"] is not None:
                bg = grp.create_group("best")
                bg.create_dataset("fx", data=np.float64(_num(b["fx"])))
                bg.create_dataset("time", data=np.float64(_num(b["time"])))
                bg.create_dataset("n_eval", data=np.int64(b["n_eval"]))
                if b["x"] is not None:
                    bg.create_dataset("x", data=np.array(b["x"], dtype="f8"))

            # /anytime when the record is on (null in the JSON when it is off)
            a = w.get("anytime")
            if a is not None:
                ag = grp.create_group("anytime")
                ag.create_dataset("time", data=np.array(a["time"], dtype="f8"))
                ag.create_dataset("n_eval", data=np.array(a["n_eval"], dtype="i8"))
                ag.create_dataset("fx", data=np.array(a["fx"], dtype="f8"))

            # /csv/<file> only when that CSV was there; every column a double
            csvg = grp.create_group("csv")
            for fname, cols in w["csv"].items():
                if not cols:
                    continue
                fg = csvg.create_group(fname)
                for col, vals in cols.items():
                    fg.create_dataset(col, data=np.array(vals, dtype="f8"))

            if w["log"] is not None:
                grp.create_dataset(
                    "log", data=w["log"],
                    dtype=h5py.string_dtype(encoding="utf-8"))


def write_json(path, doc):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh)


def build(tmp, name, mutate_json=None, mutate_h5=None):
    """A run directory holding a hand-built pair, optionally mutated."""
    d = os.path.join(tmp, name)
    os.makedirs(d)
    doc = base_doc()
    write_h5(os.path.join(d, "results.h5"), doc)
    if mutate_h5 is not None:
        import h5py
        with h5py.File(os.path.join(d, "results.h5"), "a") as f:
            mutate_h5(f)
    if mutate_json is not None:
        mutate_json(doc)
    write_json(os.path.join(d, "results.json"), doc)
    return d


def run_case(d):
    """compare_all on one directory, with its chatter captured."""
    buf = io.StringIO()
    keep = sys.stdout
    sys.stdout = buf
    try:
        rc, totals = C.compare_all([d])
    finally:
        sys.stdout = keep
    return rc, totals, buf.getvalue()


def case(tmp, name, what, expect, mutate_json=None, mutate_h5=None,
         show=False):
    """One expectation: (rc, mismatches, only_json, only_h5)."""
    d = build(tmp, name, mutate_json, mutate_h5)
    rc, totals, out = run_case(d)
    # n_mismatch, not len(mismatches): array() prints at most three lines per
    # column and counts every differing element, so the two part company on
    # the "manybad" case below.
    got = (rc, totals.n_mismatch, len(totals.only_json),
           len(totals.only_h5))
    good = got == expect
    ok(good, "%s -- rc/mismatches/only-json/only-h5 = %s" % (what, (got,)))
    if show or not good:
        print("--- comparator output for %s ---" % name)
        for line in out.rstrip("\n").split("\n"):
            print("    " + line)
        print("--- end ---")
    return d, totals


def main():
    try:
        import h5py                                            # noqa: F401
    except ImportError:
        print("SKIP: h5py is not importable, so the hand-built pair cannot be "
              "written")
        return 0

    tmp = tempfile.mkdtemp(prefix="cmp53_")
    print("fixture root: %s" % tmp)
    print()

    # ---- 1. the twin, untouched -------------------------------------------
    d, totals = case(
        tmp, "twin", "an untouched twin compares clean", (0, 0, 0, 0))
    ok(totals.compared > 60,
       "the untouched twin compared %d fields, not a handful" % totals.compared)
    # Four, and which four is the point: rank 0 has no /best, no
    # /csv/convergence and no /log; rank 1 has no /csv/percentage. Those are
    # exactly the shapes a real saCeSS run produces, and if the comparator ever
    # stopped recognising one of them it would start counting it as a mismatch
    # or as only-in-json instead.
    ok(totals.equivalences == 4,
       "%d documented absent/empty equivalences were exercised (rank 0's "
       "best, convergence CSV and log; rank 1's percentage CSV)"
       % totals.equivalences)
    ok(totals.divergences >= 3,
       "%d documented divergences were exercised (DBL_MAX <-> null on VTR and "
       "time_vtr, absent local_solver <-> \"\")" % totals.divergences)
    twin_div = totals.divergences

    # ---- 2. THE RED CASE: one deliberate mismatch -------------------------
    print()
    print("RED: one integer of one CSV column changed on the JSON side only")

    def one_off(doc):
        doc["workers"][1]["csv"]["convergence"]["N_evals"][1] = 301

    dred, totals = case(
        tmp, "red_one", "ONE deliberate mismatch is found, and only one",
        (1, 1, 0, 0), mutate_json=one_off, show=True)
    ok(totals.mismatches and "N_evals" in totals.mismatches[0],
       "the mismatch names the field that was changed (%s)"
       % (totals.mismatches[0] if totals.mismatches else "none reported"))

    # "exit 1" is a property of the program, so run the program.
    proc = subprocess.run(
        [sys.executable, os.path.join(HERE, "compare_json_h5.py"), dred],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print("--- compare_json_h5.py %s ---" % os.path.basename(dred))
    for line in proc.stdout.decode("utf-8", "replace").rstrip("\n").split("\n"):
        print("    " + line)
    print("--- exit code %d ---" % proc.returncode)
    ok(proc.returncode == 1,
       "run as a program on the mismatching pair, it exits 1")

    # ---- 3. doubles are compared EXACTLY, after the %.17g round trip -----
    # Task 5.5 replaced the 1e-15 relative tolerance with exact equality. The
    # two files are written from the same doubles in memory and %.17g
    # round-trips a double without loss, so there is nothing for a tolerance
    # to absorb -- and 1e-15 is about 4.5 ulp, which is why the 5.3 report had
    # a deliberate 1-ulp perturbation passing. These cases are the proof that
    # it no longer does, at 1, 4 and 100 ulp, and that the round trip is still
    # in front of the comparison.
    print()
    ulp = math.ulp(5.0)

    def one_ulp(doc):
        doc["global"]["fx"] = 5.0 + ulp

    case(tmp, "ulp1",
         "ONE ulp apart (2.2e-16 relative) is caught -- the case that used to "
         "pass under rtol 1e-15", (1, 1, 0, 0), mutate_json=one_ulp)

    def four_ulp(doc):
        doc["global"]["fx"] = 5.0 + 4 * ulp

    case(tmp, "ulp4", "4 ulp apart (7.1e-16 relative) is caught", (1, 1, 0, 0),
         mutate_json=four_ulp)

    def hundred_ulp(doc):
        doc["global"]["fx"] = 5.0 + 100 * ulp

    case(tmp, "ulp100", "100 ulp apart (1.8e-14 relative) is caught",
         (1, 1, 0, 0), mutate_json=hundred_ulp)

    def same_double_written_twice(doc):
        doc["global"]["time"] = float("%.17g" % doc["global"]["time"])

    case(tmp, "roundtrip",
         "the %.17g round trip is still in front: the same double compares "
         "equal", (0, 0, 0, 0), mutate_json=same_double_written_twice)

    # ---- 4. null is only correct opposite DBL_MAX ------------------------
    print()

    def vtr_is_a_number(doc):
        doc["run"]["VTR"] = 3.0

    case(tmp, "notnull",
         "a JSON number opposite a DBL_MAX attribute is a mismatch",
         (1, 1, 0, 0), mutate_json=vtr_is_a_number)

    def time_vtr_finite(f):
        del f["global"]["time_vtr"]
        f["global"].create_dataset("time_vtr", data=3.0)

    case(tmp, "nullbad",
         "a JSON null opposite a FINITE HDF5 double is a mismatch",
         (1, 1, 0, 0), mutate_h5=time_vtr_finite)

    # ---- 4b. the three divergences the 5.2 review named -------------------
    print()

    # 1. an absent string: null in the JSON, "" in the HDF5. The untouched twin
    # already carries one (local_solver); what has to hold besides is that the
    # rule is for STRINGS and for "" only.
    def solver_is_named_in_h5(f):
        del f.attrs["local_solver"]
        f.attrs["local_solver"] = b"dhc"

    case(tmp, "nullstr",
         "a JSON null opposite a NON-EMPTY HDF5 string is a mismatch",
         (1, 1, 0, 0), mutate_h5=solver_is_named_in_h5)

    def solver_is_empty_in_json(doc):
        doc["run"]["local_solver"] = ""

    case(tmp, "emptystr",
         'a JSON "" opposite an HDF5 "" is an ordinary equal string, not a '
         "divergence", (0, 0, 0, 0), mutate_json=solver_is_empty_in_json)

    # 2. /global/x: written only when bestx_value is there and dim > 0, while
    # the JSON always emits the key.
    def x_is_null(doc):
        doc["global"]["x"] = None

    def drop_global_x(f):
        del f["global"]["x"]

    _d, t = case(tmp, "gxnull",
                 "a null global.x with no /global/x is a documented "
                 "divergence, not a mismatch", (0, 0, 0, 0),
                 mutate_json=x_is_null, mutate_h5=drop_global_x)
    ok(t.divergences > twin_div,
       "and it is counted on the divergence line (%d, up from the twin's %d)"
       % (t.divergences, twin_div))

    case(tmp, "gxvalues",
         "a global.x that carries values with no /global/x is only-in-json, "
         "and fails", (1, 0, 1, 0), mutate_h5=drop_global_x)

    # 3. num_workers: npresent in the JSON, merged in the HDF5.
    def fewer_merged(f):
        del f.attrs["num_workers"]
        import numpy as np
        f.attrs["num_workers"] = np.int32(1)

    _d, t = case(tmp, "nworkers",
                 "num_workers differing between the formats is a MISMATCH",
                 (1, 1, 0, 0), mutate_h5=fewer_merged)
    ok(t.mismatches and "counts the parts merged" in t.mismatches[0],
       "and the message names both counts: %s"
       % (t.mismatches[0] if t.mismatches else "none reported"))

    # ---- 5. present here, absent there: reported AND failed --------------
    # Until task 5.5 these went on their own line and left the exit code at 0.
    # A field that is in one format and not the other is precisely the failure
    # this comparator exists to catch, so it exits 1 now -- the documented
    # divergences are the named exceptions, and they still do not.
    print()

    def extra_dset(f):
        f["global"].create_dataset("extra", data=1.0)

    case(tmp, "onlyh5",
         "a dataset the JSON has nowhere is only-in-h5 and FAILS",
         (1, 0, 0, 1), mutate_h5=extra_dset)

    def extra_key(doc):
        doc["global"]["extra"] = 1.0

    case(tmp, "onlyjson",
         "a key the HDF5 has nowhere is only-in-json and FAILS",
         (1, 0, 1, 0), mutate_json=extra_key)

    def extra_worker_attr(f):
        f["worker_1"].attrs["stray"] = 2

    case(tmp, "strayattr",
         "a stray /worker_N attribute is only-in-h5 and FAILS", (1, 0, 0, 1),
         mutate_h5=extra_worker_attr)

    # The root-attribute bucket. root_block() used to put a MISSING HDF5
    # `format` / `num_workers` on the only_h5 list -- the JSON is the side
    # that HAS it -- and never struck the JSON leaf off, so leftovers() then
    # reported the same fact a second time under only_json. Two lines, one of
    # them in the wrong bucket. Exactly one only-in-json entry, and nothing
    # else, is the whole expectation.
    def drop_h5_format(f):
        del f.attrs["format"]

    _d, t = case(tmp, "noh5format",
                 "an HDF5 root without `format` is ONE only-in-json entry",
                 (1, 0, 1, 0), mutate_h5=drop_h5_format)
    ok(len(t.only_json) == 1 and "format" in t.only_json[0] and not t.only_h5,
       "and it names format, on the JSON side, once (%s)"
       % (t.only_json[0] if t.only_json else "nothing reported"))

    def drop_h5_num_workers(f):
        del f.attrs["num_workers"]

    _d, t = case(tmp, "noh5nw",
                 "an HDF5 root without `num_workers` is ONE only-in-json "
                 "entry", (1, 0, 1, 0), mutate_h5=drop_h5_num_workers)

    # ---- 6. absent-vs-empty is an equivalence, disagreeing is not --------
    print()

    def null_a_real_best(doc):
        doc["workers"][1]["best"]["fx"] = None

    case(tmp, "bestnull",
         "a JSON null best next to an HDF5 /best that exists is a mismatch",
         (1, 1, 0, 0), mutate_json=null_a_real_best)

    def empty_a_real_csv(doc):
        doc["workers"][1]["csv"]["convergence"] = {}

    case(tmp, "csvempty",
         "an empty JSON csv object next to an HDF5 group with columns is a "
         "mismatch", (1, 1, 0, 0), mutate_json=empty_a_real_csv)

    def drop_a_column(doc):
        del doc["workers"][1]["csv"]["convergence"]["N_Migration"]

    case(tmp, "csvcol",
         "a column missing from the JSON is only-in-h5, and fails",
         (1, 0, 0, 1), mutate_json=drop_a_column)

    # ---- 7. strings, lengths and the log ---------------------------------
    print()

    def touch_the_log(doc):
        doc["workers"][1]["log"] = LOGTEXT.replace("hi", "ho")

    case(tmp, "logtext", "one character of the log text is a mismatch",
         (1, 1, 0, 0), mutate_json=touch_the_log)

    def touch_a_string(doc):
        doc["run"]["method"] = "saCeSs"

    case(tmp, "strcase", "strings are compared case-sensitively",
         (1, 1, 0, 0), mutate_json=touch_a_string)

    def shorten_a_curve(doc):
        doc["workers"][1]["convergence"]["fx"] = [10.0]

    case(tmp, "shortcurve",
         "a curve one row short is a mismatch, not a silent zip()",
         (1, 1, 0, 0), mutate_json=shorten_a_curve)

    # ---- 7a. the anytime record (2026-10-20) ------------------------------
    # /worker_N/anytime against workers[].anytime: the arrays exactly, an
    # absent group next to a null as the record switched off, and rows on one
    # side only as a failure.
    print()

    def anytime_fx(doc):
        doc["workers"][1]["anytime"]["fx"][1] = 5.5

    case(tmp, "anytime_fx", "one anytime fx changed is a mismatch",
         (1, 1, 0, 0), mutate_json=anytime_fx)

    def anytime_ne(doc):
        doc["workers"][1]["anytime"]["n_eval"][0] = 8

    case(tmp, "anytime_ne", "one anytime n_eval changed is a mismatch",
         (1, 1, 0, 0), mutate_json=anytime_ne)

    def drop_h5_anytime(f):
        del f["worker_1"]["anytime"]

    # one mismatch for the group, and the three JSON arrays nothing compared
    case(tmp, "anytime_h5", "anytime rows in the JSON and no /anytime in the HDF5 fail",
         (1, 1, 3, 0), mutate_h5=drop_h5_anytime)

    def drop_json_anytime(doc):
        del doc["workers"][1]["anytime"]

    case(tmp, "anytime_json", "an /anytime group with no JSON key is only-in-h5 (its three datasets)",
         (1, 0, 0, 3), mutate_json=drop_json_anytime)

    def anytime_off(doc):
        doc["workers"][1]["anytime"] = None

    _d, t = case(tmp, "anytime_off", "the record off: no group <-> null compares clean",
                 (0, 0, 0, 0), mutate_json=anytime_off, mutate_h5=drop_h5_anytime)
    ok(t.equivalences == 5,
       "and is counted as one more absent/empty equivalence (%d)" % t.equivalences)

    # ---- 7b. the report cap is not the count -----------------------------
    # array() lists the first three differing elements of a column and
    # summarises the rest on one line. The LINES are capped; the COUNT is not,
    # or a column that drifted in ten places would be reported as four
    # mismatches and the summary would understate the damage.
    print()

    def five_of_six(doc):
        col = doc["workers"][1]["csv"]["convergence"]["Time"]
        for i in range(5):
            col[i] = col[i] + 1.0

    _d, t = case(tmp, "manybad",
                 "FIVE differing elements of one column count as five",
                 (1, 5, 0, 0), mutate_json=five_of_six)
    ok(len(t.mismatches) == 4,
       "and are reported on four lines: three elements plus one summary "
       "(got %d)" % len(t.mismatches))
    ok(any("and 2 more elements differ" in m for m in t.mismatches),
       "the summary line says how many were not listed")

    # ---- 8. a half pair fails --------------------------------------------
    print()
    d = build(tmp, "halfpair")
    os.remove(os.path.join(d, "results.h5"))
    rc, totals, _out = run_case(d)
    ok(rc == 1 and totals.n_mismatch == 1,
       "a results.json with no results.h5 fails rather than passing "
       "vacuously")

    rc, totals, _out = run_case(os.path.join(tmp, "no_such_dir_at_all"))
    ok(rc == 1, "nothing to compare is a failure, not an empty success")

    print()
    if FAILS:
        print("%d expectation(s) failed:" % len(FAILS))
        for w in FAILS:
            print("   - " + w)
        return 1
    print("compare_json_h5.py behaves on all %d hand-built expectations"
          % len(CHECKS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
