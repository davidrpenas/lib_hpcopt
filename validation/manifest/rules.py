"""What a run of this library writes, per version of its output layer.

The inventories (formats_<version>.tsv) say which LINES each version can
produce; this module adds what no format string says: which FILES a method
writes, in which directory, under which switches, and the shape of the merged
files. expected_files() is the head behaviour measured on short seeded runs of
the nine methods on 2026-10-17 ($PROG/D/explore/t4, seqv1); the v2023 and
v2024 branches are what the surviving 2024 runs show (task 8 checks all of them).
"""
import json as _json
import os
import re

from . import fmtregex, method_lines

HERE = os.path.dirname(os.path.abspath(__file__))
VERSIONS = ("v2023", "v2024", "b2", "head")
MPI_METHODS = ("CeSS", "saCeSS", "aCeSS_dist", "eSSm", "hyper", "saCDE", "coshade")
SEQ_METHODS = ("ScatterSearch", "shade")
NO_RANK0_CONVERGENCE = ("saCeSS", "hyper", "saCDE", "coshade")   # initprintfile_(..., master=1)
CESS_PLOT = ("CeSS", "saCeSS")                                    # plot_file_cess: rank 1 writes the .m
# The masters that evaluate nothing, and so make no anytime row. COSHADE's
# master is not one of them: it evaluates its probes (coshade.f90, phase 4).
NO_RANK0_EVALUATION = ("saCeSS", "hyper", "saCDE")

CSV_HEADERS = {
    "convergence": "Time,BestFx,N_evals,N_Call_Local_solver,N_Migration",
    "gantt": "Time,State",
    "hyper_gantt": "Time,Metaheuristic",
    "percentage": "Time,BestFx,Percentage",
}
_F20 = r"-?(?:\d+\.\d{20}|inf|nan)"
_F6 = r"-?(?:\d+\.\d{6}|inf|nan)"
CSV_ROWS = {
    "convergence": re.compile(r"^%s,%s,-?\d+,-?\d+,-?\d+$" % (_F20, _F20)),
    "gantt": re.compile(r"^%s,-?\d+$" % _F20),
    "hyper_gantt": re.compile(r"^%s,-?\d+$" % _F20),
    "percentage": re.compile(r"^%s,%s,%s$" % (_F20, _F6, _F6)),
}
# THE ANYTIME RECORD'S FLUSHED COPY (src/output/anytime.c), anytime_id<N>.csv:
# its own header, a finite %.17g time and fx and an integer n_eval per row. It is
# not one of the four embedded CSVs above -- its rows are /worker_N/anytime and
# "anytime", written natively -- so it is kept out of CSV_HEADERS, which is also
# the set of /csv groups and JSON csv keys.
_G17 = r"-?\d+(?:\.\d+)?(?:e[+-]\d+)?"
ANYTIME_HEADER = "time,n_eval,fx"
ANYTIME_ROW = re.compile(r"^%s,\d+,%s$" % (_G17, _G17))
FILE_HEADERS = dict(CSV_HEADERS, anytime=ANYTIME_HEADER)
FILE_ROWS = dict(CSV_ROWS, anytime=ANYTIME_ROW)
ANYTIME_DATASETS = {"time", "n_eval", "fx"}


def evaluating_ranks(method, nproc):
    """The ranks that evaluate the objective, hence the ones with an anytime row."""
    if method in SEQ_METHODS:
        return [0]
    return [r for r in range(nproc) if r != 0 or method not in NO_RANK0_EVALUATION]

# The stdout lines output.c does not write (the methods, the dispatcher, the
# local solvers) are ONE table, in method_lines.py: edit it there, never here.

# the order the head banners come in; a suite repeats the result part per run
STDOUT_ANCHORS_HEAD = [
    r"^== PARALLEL SACESS OPTIMIZATION LIBRARY =+$",
    r"^\* SOLVER :: ",
    r"^    Solver version : ",
    r"^    Topology       : ",
    r"^    Max\.Evals      : ",
    r"^    Max\.Time\(s\)    : ",
    r"^    Local Solver   : ",
    r"^\* TOTAL PROCESSORS USED :: \d+$",
    r"^\* TYPE OF BENCKMARK :: ",
    r"^    Name                     : ",
    r"^    Number of parameters     : \d+$",
    r"^\*{12} SLAVE INFORMATION \*+$",
    r"^TOTAL TIME TO REACH VTR : ",
    r"^TOTAL EVALUATIONS       : -?\d+$",
    r"^AVERAGE ITERATIONS      : ",
    r"^EVALUATION FAILED       : -?\d+$",
    r"^EVALUATIONS REFUSED BY THE BUDGET GUARD \(time or evaluations\) : -?\d+$",
    r"^f-\d+ DIM \d+ fbest: ",
    r"^\*{12} GRAPHS GENERATED \*+$",
    r"^ GRAPH PATH               : ",
]

H5_ROOT_ATTRS = {"format", "num_workers", "benchmark_type", "dim", "VTR", "VTR_default", "max_eval",
                 "maxtime", "n_run", "seed", "method", "local_solver", "local_solvers", "log_search",
                 "input_file", "output_dir",
                 "nproc", "log_scale", "translation"}
H5_GLOBAL = {"fx", "n_eval", "time", "time_vtr", "iterations", "totaltime", "fail_evals"}
H5_WORKER_ATTRS = {"idp", "is_master", "benchmark_type", "dim", "VTR", "VTR_default", "max_eval",
                   "maxtime", "n_run"}
JSON_RUN = H5_ROOT_ATTRS - {"format", "num_workers"}
# HPCOPT_SHADE_NP0 (experimental; src/method_module/shade_np0.c): the root
# attribute and run key of a shade run whose initial population came from the
# environment. Absent whenever the 18*nvar rule held.
ROOT_OPTIONAL = {"shade": {"shade_np0"}}


def load_tsv(version):
    rows = []
    with open(os.path.join(HERE, "formats_%s.tsv" % version), encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            st, fn, fmt = line.rstrip("\n").split("\t", 2)
            rows.append((st, fn, fmt))
    return rows


_MATCHERS = {}


def _matcher(version, stream, extra=()):
    key = (version, stream)
    if key not in _MATCHERS:
        fmts = [f for st, _fn, f in load_tsv(version) if st == stream]
        _MATCHERS[key] = fmtregex.LineMatcher(fmts, extra)
    return _MATCHERS[key]


def log_matcher(version):
    return _matcher(version, "logfile")


def stdout_matcher(version):
    return _matcher(version, "stdout", method_lines.patterns())


def expected_files(version, method, nproc, detail=1, hdf5=0, json_=0, logfile=1, verbose=0):
    """-> (inside, sibling): name -> kind in the run directory, and suffix -> kind
    of the files written NEXT to it ("<rundir>.m")."""
    seq = method in SEQ_METHODS
    inside, sibling = {}, {}
    writes = bool(detail) or (version == "head" and bool(hdf5 or json_))
    if seq and not verbose:
        writes = False        # scattersearch.f90/shade.f90 call initprintfile only with iterprint
    if writes:
        ranks = [0] if seq else list(range(nproc))
        if seq:
            conv = [0]
        elif method in NO_RANK0_CONVERGENCE:
            conv = [r for r in ranks if r != 0]
        else:
            conv = ranks
        for r in conv:
            inside["convergence_id%d.csv" % r] = "convergence"
        if version != "head" or logfile:
            for r in ranks:
                inside["logfile_id%d" % r] = "logfile"
        if not seq or method == "shade":
            # sequential shade calls initprintfile_ with par=1: the parallel
            # branch opens the three files and, without MPI2, never writes them
            for r in ranks:
                inside["gantt_id%d.csv" % r] = "empty" if seq else "gantt"
                if version != "v2024":
                    inside["hyper_gantt_id%d.csv" % r] = "empty" if seq else "hyper_gantt"
            inside["percentage_id0.csv"] = "empty" if seq else "percentage"
        if seq:
            inside["convergence_id0.m"] = "convergence_m"
        else:
            inside["gantt.m"] = "gantt_m"
            suffix = ".csv.m" if version == "v2023" else ".m"
            if method in CESS_PLOT:
                inside["convergence_id1" + suffix] = "convergence_m"
                inside["percentage_id0.m"] = "percentage_m"
            elif method in NO_RANK0_CONVERGENCE:
                # plot_file names the plot after rank 0's output_graph, which for
                # a master is the run directory itself: "<rundir>.m", outside it.
                # And it is a flat script: data lines first, no convergence()
                # header (and no prev_interpol helper, which it calls).
                sibling[".m"] = "convergence_flat_m"
            else:
                inside["convergence_id0" + suffix] = "convergence_m"
            if version == "v2023":
                inside["hyper_gantt.m"] = "hyper_gantt_m"
    if version == "head":
        if not detail and (hdf5 or json_):
            inside = {}       # output_drop_detail_files after a complete merge
        elif detail:
            # the anytime record's text file, one per rank that made a row, written
            # whenever the run writes files -- whatever <verbose> says -- and
            # dropped with the detail files above
            for r in evaluating_ranks(method, nproc):
                inside["anytime_id%d.csv" % r] = "anytime"
        if hdf5:
            inside["results.h5"] = "h5"
        if json_:
            inside["results.json"] = "json"
    return inside, sibling


def _read_lines(path):
    with open(path, encoding="latin-1") as fh:
        return fh.read().split("\n")


def _sample(n, sample):
    if sample <= 0 or n <= 2 * sample:
        return range(n)
    return list(range(sample)) + list(range(n - sample, n))


def maxtime_row(rows, maxtime):
    """The extra row extendconvergencemaxtime used to append: Time printed as
    maxtime itself, BestFx and N_evals repeated from the row before."""
    if maxtime is None or len(rows) < 2:
        return None
    last, prev = rows[-1].split(","), rows[-2].split(",")
    if len(last) >= 3 and len(prev) >= 3 and last[0] == "%.20f" % maxtime and last[1:3] == prev[1:3]:
        return rows[-1]
    return None


def csv_problems(path, kind, sample=0, maxtime=None):
    lines = _read_lines(path)
    if lines and lines[-1] == "":
        lines = lines[:-1]
    if kind == "empty":
        return [] if os.path.getsize(path) == 0 else ["expected an empty file, it has %d bytes" % os.path.getsize(path)]
    if not lines:
        return ["empty, expected the header %r" % FILE_HEADERS[kind]]
    probs = []
    if lines[0] != FILE_HEADERS[kind]:
        probs.append("header %r, expected %r" % (lines[0], FILE_HEADERS[kind]))
    rows = lines[1:]
    bad = [rows[i] for i in _sample(len(rows), sample) if not FILE_ROWS[kind].match(rows[i])]
    if bad:
        probs.append("%d row(s) do not match the row format, first %r" % (len(bad), bad[0]))
    if kind == "anytime":
        # a record: at least one row, fx strictly decreasing, time and n_eval
        # non-decreasing, time from the run's start
        good = [r.split(",") for r in rows if ANYTIME_ROW.match(r)]
        if not rows:
            probs.append("a record file with no row (the file is made at the first row)")
        elif good and (float(good[0][0]) < 0.0 or not all(
                float(b[2]) < float(a[2]) and float(b[0]) >= float(a[0]) and int(b[1]) >= int(a[1])
                for a, b in zip(good, good[1:]))):
            probs.append("the rows are not a record: fx strictly decreasing, time and n_eval non-decreasing, "
                         "time >= 0")
    if kind == "convergence":
        row = maxtime_row(rows, maxtime)
        if row is not None:
            probs.append("the last row is the maxtime extension (Time = maxtime, BestFx and N_evals repeated): %r" % row)
    return probs


def lines_problems(path, matcher, what, sample=0):
    lines = _read_lines(path)
    if lines and lines[-1] == "":
        lines = lines[:-1]
    bad = [lines[i] for i in _sample(len(lines), sample) if not matcher(lines[i])]
    return ["%d line(s) match no %s format, first %r" % (len(bad), what, bad[0][:200])] if bad else []


def m_problems(kind, text):
    lines = text.split("\n")
    first = lines[0] if lines else ""
    probs = []
    if kind == "convergence_m":
        if first != "function [ timeline linebest ] = convergence()":
            probs.append("first line %r is not the convergence() header" % first[:80])
        for var in ("x", "p"):
            if not any(re.match(r"^%s\d+(_\d+)? = \[ " % var, l) for l in lines):
                probs.append("no %s<k> = [ ... ] data line" % var)
        if not text.rstrip().endswith("end"):
            probs.append("does not end with 'end'")
    elif kind == "convergence_flat_m":
        if not first.startswith("x1_1 = [ "):
            probs.append("first line %r is not the x1_1 data line of a flat plot" % first[:80])
        if not any(l.startswith("stairs(timeline,linebest") for l in lines):
            probs.append("no stairs(timeline,linebest,...) plot")
        if not text.rstrip().endswith("end"):
            probs.append("does not end with 'end'")
    elif kind == "gantt_m":
        if first != "clear all;":
            probs.append("first line %r is not 'clear all;'" % first[:80])
        if "h = barh(slots,'stacked');" not in lines:
            probs.append("no barh(slots,'stacked') plot")
    elif kind == "percentage_m":
        # A percentage CSV with no row: the master recorded no migration in a
        # short run (seen on BBOB f5 at 1 s, a flaky failure of block 1x
        # before this rule knew the shape). Since 2026-10-23 (D38)
        # matlab_plot_file_porcentage writes one comment line for it,
        # "% porcent0: no row in ...", and no plot; before, a bare " ];" that
        # left the rest of the .m reading an undefined porcent0 -- still
        # accepted here, so an older binary can be held to the manifest
        # (HPCOPT_MPI_BIN; the reference binary of 2026-10-20,
        # CORE_mpi_8040696, writes it).
        if not (first.startswith("porcent0 = [ ") or first.startswith("% porcent0: no row in ")
                or first == " ];"):
            probs.append("first line %r is not 'porcent0 = [ ...' (nor the comment, or the older ' ];', "
                         "of a plot with no row)" % first[:80])
    elif kind == "hyper_gantt_m":
        if not text.strip():
            probs.append("empty")
    return probs


def _csv_cols(kind):
    return set(CSV_HEADERS[kind].split(","))


def h5_problems(path, method, nproc, logfile, maxtime=None, local_solvers=None):
    try:
        import h5py
    except ImportError:
        # a results.h5 that cannot be opened must not pass as if it had been checked
        return ["h5py is not available, so results.h5 cannot be checked "
                "(the gate environment has it: module load cesga/2020 gcc python/3.10.8)"]
    probs = []
    with h5py.File(path, "r") as f:
        root = set(f.attrs.keys())
        allowed_root = H5_ROOT_ATTRS | ROOT_OPTIONAL.get(method, set())
        if not (H5_ROOT_ATTRS <= root <= allowed_root):
            probs.append("root attributes: missing %s, unexpected %s" % (sorted(H5_ROOT_ATTRS - root), sorted(root - allowed_root)))
        if local_solvers is not None:
            v = f.attrs.get("local_solvers")
            v = v.decode() if isinstance(v, bytes) else v       # fixed-length strings come back as bytes
            if v != local_solvers:
                probs.append("root attribute local_solvers is %r, expected %r" % (v, local_solvers))
        names = set(f.keys())
        workers = ["worker_%d" % r for r in range(nproc)]
        if names != set(["global"] + workers):
            probs.append("top level %s, expected global + %s" % (sorted(names), workers))
        if "global" in f:
            g = set(f["global"].keys())
            if not (H5_GLOBAL <= g <= H5_GLOBAL | {"x"}):
                probs.append("/global holds %s" % sorted(g))
        for w in workers:
            if w not in f:
                continue
            grp = f[w]
            if set(grp.attrs.keys()) != H5_WORKER_ATTRS:
                probs.append("/%s attributes %s" % (w, sorted(grp.attrs.keys())))
            top = set(grp.keys())
            allowed = {"convergence", "best", "csv", "log", "anytime"}
            if method == "coshade":
                allowed |= {"settings", "reception"}
            if "convergence" not in top or not top <= allowed:
                probs.append("/%s holds %s" % (w, sorted(top)))
            # the anytime record: always there on these (box-constrained) runs,
            # three datasets of one length
            if "anytime" not in top:
                probs.append("/%s has no anytime group" % w)
            elif set(grp["anytime"].keys()) != ANYTIME_DATASETS \
                    or len(set(grp["anytime"][k].shape for k in grp["anytime"].keys())) != 1:
                probs.append("/%s/anytime holds %s" % (w, sorted(
                    (k, grp["anytime"][k].shape) for k in grp["anytime"].keys())))
            if "log" in top and not logfile:
                probs.append("/%s/log present with <logfile>0" % w)
            if "csv" in grp:
                for kind in grp["csv"].keys():
                    if kind not in CSV_HEADERS:
                        probs.append("/%s/csv/%s is not a CSV this library writes" % (w, kind))
                    elif set(grp["csv"][kind].keys()) != _csv_cols(kind):
                        probs.append("/%s/csv/%s columns %s" % (w, kind, sorted(grp["csv"][kind].keys())))
                if maxtime is not None and "convergence" in grp["csv"]:
                    c = grp["csv"]["convergence"]
                    rows = ["%.20f,%r,%d" % (t, fx, int(ne)) for t, fx, ne in
                            zip(c["Time"][:], c["BestFx"][:], c["N_evals"][:])]
                    if maxtime_row(rows, maxtime) is not None:
                        probs.append("/%s/csv/convergence ends with the maxtime extension row" % w)
    return probs


def json_problems(path, method, nproc, logfile, maxtime=None, local_solvers=None):
    with open(path, encoding="utf-8") as fh:
        d = _json.load(fh)
    probs = []
    if set(d) != {"format", "run", "global", "num_workers", "workers"} or d.get("format") != "hpcopt-results/1":
        probs.append("top-level keys %s / format %r" % (sorted(d), d.get("format")))
    if not (JSON_RUN <= set(d.get("run", {})) <= JSON_RUN | ROOT_OPTIONAL.get(method, set())):
        probs.append("run keys %s" % sorted(d.get("run", {})))
    got = d.get("run", {}).get("local_solvers")
    if local_solvers is not None and got != local_solvers:
        probs.append("run.local_solvers is %r, expected %r" % (got, local_solvers))
    if set(d.get("global", {})) != H5_GLOBAL | {"x"}:
        probs.append("global keys %s" % sorted(d.get("global", {})))
    ws = d.get("workers", [])
    if len(ws) != nproc or d.get("num_workers") != nproc:
        probs.append("%d workers (num_workers %r), expected %d" % (len(ws), d.get("num_workers"), nproc))
    for w in ws:
        want = {"idp", "is_master", "run", "convergence", "best", "csv", "log", "anytime"}
        if method == "coshade":
            want |= {"settings"} | ({"reception"} if w.get("idp") != 0 else set())
        if set(w) != want:
            probs.append("worker %r keys %s" % (w.get("idp"), sorted(w)))
        a = w.get("anytime")
        if not (isinstance(a, dict) and set(a) == ANYTIME_DATASETS
                and len(set(len(a[k]) for k in a)) == 1):
            probs.append("worker %r anytime is not three equal-length arrays: %r"
                         % (w.get("idp"), a if not isinstance(a, dict) else sorted(a)))
        if set(w.get("csv", {})) != set(CSV_HEADERS):
            probs.append("worker %r csv keys %s" % (w.get("idp"), sorted(w.get("csv", {}))))
        if not logfile and w.get("log") is not None:
            probs.append("worker %r carries a log with <logfile>0" % w.get("idp"))
        conv = w.get("csv", {}).get("convergence") or {}
        if maxtime is not None and conv:
            rows = ["%.20f,%r,%d" % (t, fx, ne) for t, fx, ne in zip(conv["Time"], conv["BestFx"], conv["N_evals"])]
            if maxtime_row(rows, maxtime) is not None:
                probs.append("worker %r csv.convergence ends with the maxtime extension row" % w.get("idp"))
    return probs
