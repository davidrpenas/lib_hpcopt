#!/usr/bin/env python3
"""Turn phase-6 run directories into rows of the parallel-matrix evidence table.

One row per run directory produced by validation/job_parallel_matrix.sh. Every
column is derived from a file that run left behind; nothing is inferred and
nothing is defaulted silently. A column that cannot be derived prints as
"n/a(<reason>)" rather than as 0, because a zero cooperation counter and an
absent logfile are opposite findings and the table has to keep them apart.

Usage:
    module load cesga/2020 python/3.10.8      # for h5py
    python3 validation/collect_parallel_matrix.py <run_dir> [<run_dir> ...]
    python3 validation/collect_parallel_matrix.py --root <run_folder>
    ... [--csv out.csv] [--markdown] [--strict]

--strict turns the table into a gate: exit 1 if any run directory is missing or
holds no rc.txt, or if any cell is "n/a(...)" for a reason that is not one of
the by-design gaps in BENIGN_NA. It exists because an n/a that means "the probe
was off on purpose" and an n/a that means "the logfile is not there" read the
same in a table and must not be signed off the same way.

A run directory is any directory holding meta.txt, rc.txt, stdout.log or
stderr.log, or one holding a run/ subdirectory. NOT rc.txt alone: that is the
LAST file the job writes, so keying discovery on it hides exactly the runs that
failed before the end -- a full quota, a dead node, a wall-clock kill -- and a
row missing from a 32-row matrix is not even a question, while a row reading
rc = n/a(missing rc.txt) is a finding. --root walks a tree and collects every
such directory, and does not descend into one it has accepted.

Columns and where each comes from
---------------------------------
  method              meta.txt method=, else <method name="..."> in input.xml
  layout              meta.txt layout=
  hosts_x_ranks       hostlist.txt (`srun hostname | sort | uniq -c`):
                      "<distinct hosts>x<total ranks>" plus the per-host counts
  rc                  rc.txt
  wall_s              wall.txt
  results_h5          count of run/**/results.h5; with h5py, "<ok>/<found>"
                      where ok means the file opens and its num_workers
                      attribute equals the layout's rank count (flagged as
                      unverified when nothing says what that count should be)
  mpi_err             occurrences of MPI_ERR in stderr.log
  probe_outstanding   sum of outstanding= over the probe's per-rank summary
                      lines in stderr.log; n/a when the probe was not enabled
  evals_min/mean      "TOTAL EVALUATIONS       : <n>" in stdout.log, one per
                      solve (printresults_end; NOT in logfile_id0)
  target_hit          solves whose "TOTAL TIME TO REACH VTR :" line is a number
                      rather than "not reach", over the total number of solves
  coop_submitted      sum of "PROCESOR <p> ---> <n> submitted solutions" over
                      every run/**/logfile_id0 (output.c printcooperativeconf);
                      must be > 0 for saCeSS / hyper / saCDE / coshade
  recv_per_slave      per-slave count of "Candidate_from_Master ... is received"
                      (output.c printreceivedslave_) in run/**/logfile_id<n>,
                      n >= 1. Discarded candidates are a different line and are
                      deliberately not counted.
  asan_errors         "ERROR: AddressSanitizer" in stderr.log; n/a unless
                      meta.txt says asan=1 or the log names AddressSanitizer
"""

import argparse
import os
import re
import sys

# ---------------------------------------------------------------- patterns --
# Anchored on the exact text the C emits, so a coincidental match elsewhere in
# a log cannot be mistaken for the real thing.
RE_EVALS = re.compile(r"^TOTAL EVALUATIONS\s*:\s*(\d+)\s*$", re.M)
RE_VTR = re.compile(r"^TOTAL TIME TO REACH VTR\s*:\s*(.+?)\s*$", re.M)
# output.c:  "\tPROCESOR %d ---> %d submitted solutions\n"
RE_COOP = re.compile(r"PROCESOR\s+(\d+)\s+--->\s+(\d+)\s+submitted solutions")
RE_COOP_HDR = re.compile(r"contributions of solutions per procesor")
# output.c printreceivedslave_:
#   "\tID[%d] - RECEPTION -   Candidate_from_Master %lf is received --- ..."
RE_RECV = re.compile(r"Candidate_from_Master\s+\S+\s+is received")
# mpi_request_probe.c:
#   "MPI-PROBE rank %d: posted=%ld released=%ld outstanding=%ld overflow=%ld"
RE_PROBE = re.compile(
    r"MPI-PROBE rank (\d+): posted=(\d+) released=(\d+) "
    r"outstanding=(\d+) overflow=(\d+)"
)
RE_HOSTCOUNT = re.compile(r"^\s*(\d+)\s+(\S+)\s*$")
RE_LOGID = re.compile(r"^logfile_id(\d+)$")
RE_METHOD_XML = re.compile(r'<method name="([^"]*)">')

COOPERATIVE_COUNTER_METHODS = {"saCeSS", "hyper", "saCDE", "coshade"}

# --strict: the only n/a reasons that are a property of the run as configured
# rather than of missing evidence. Everything else -- a missing stderr.log, a
# probe that was asked for and did not appear, a cooperative method with no
# contribution counter -- fails the gate.
BENIGN_NA = (
    "probe not enabled",             # meta.txt probe=0
    "not an ASan build",             # meta.txt asan!=1 and no ASan text in the log
    "this method does not report contributions",   # CeSS / aCeSS_dist by design
)

COLUMNS = [
    "method", "layout", "hosts_x_ranks", "rc", "wall_s", "results_h5",
    "mpi_err", "probe_outstanding", "evals_min", "evals_mean",
    "target_hit", "coop_submitted", "recv_per_slave", "asan_errors",
]


def na(reason):
    return "n/a(%s)" % reason


def read(path):
    try:
        with open(path, "r", errors="replace") as fh:
            return fh.read()
    except OSError:
        return None


def read_meta(run_dir):
    text = read(os.path.join(run_dir, "meta.txt"))
    meta = {}
    if text:
        for line in text.splitlines():
            if "=" in line:
                k, _, v = line.partition("=")
                meta[k.strip()] = v.strip()
    return meta


def walk_run_files(run_dir, name_test):
    """Yield paths under run_dir/run matching name_test(basename)."""
    base = os.path.join(run_dir, "run")
    if not os.path.isdir(base):
        return
    for dirpath, _dirnames, filenames in os.walk(base):
        for fn in filenames:
            if name_test(fn):
                yield os.path.join(dirpath, fn)


# ------------------------------------------------------------ the columns ----

def col_method(run_dir, meta):
    if meta.get("method"):
        return meta["method"]
    cfg = read(os.path.join(run_dir, "input.xml"))
    if cfg:
        m = RE_METHOD_XML.search(cfg)
        if m:
            return m.group(1)
    return na("no meta.txt and no input.xml")


def col_layout(run_dir, meta):
    return meta.get("layout") or na("no layout= in meta.txt")


def col_hosts_x_ranks(run_dir, meta):
    text = read(os.path.join(run_dir, "hostlist.txt"))
    if text is None:
        return na("no hostlist.txt")
    pairs = []
    for line in text.splitlines():
        m = RE_HOSTCOUNT.match(line)
        if m:
            pairs.append((m.group(2), int(m.group(1))))
    if not pairs:
        return na("hostlist.txt has no '<count> <host>' lines")
    total = sum(c for _h, c in pairs)
    detail = ",".join("%s:%d" % (h, c) for h, c in sorted(pairs))
    return "%dx%d [%s]" % (len(pairs), total, detail)


def expected_ranks(run_dir, meta):
    try:
        return int(meta["ntasks"])
    except (KeyError, ValueError):
        pass
    text = read(os.path.join(run_dir, "hostlist.txt")) or ""
    total = sum(int(m.group(1)) for m in
                (RE_HOSTCOUNT.match(l) for l in text.splitlines()) if m)
    return total or None


def col_rc(run_dir, meta):
    text = read(os.path.join(run_dir, "rc.txt"))
    if text is None:
        # The run directory is discovered from meta.txt (or from the output it
        # left), not from this file, so a run whose rc.txt could not be written
        # -- a full quota, a node that died, a wall-clock kill -- still gets a
        # row, and the row says which one it is.
        return na("missing rc.txt -- the job never reached the end of the launch")
    return text.strip() or na("rc.txt is empty")


def col_wall(run_dir, meta):
    text = read(os.path.join(run_dir, "wall.txt"))
    if text is None:
        return na("no wall.txt")
    return text.strip() or na("wall.txt is empty")


def col_results_h5(run_dir, meta):
    found = list(walk_run_files(run_dir, lambda fn: fn == "results.h5"))
    if not found:
        return "0"
    try:
        import h5py
    except ImportError:
        return "%d (unverified: no h5py; module load python/3.10.8)" % len(found)
    want = expected_ranks(run_dir, meta)
    ok = 0
    for path in found:
        try:
            with h5py.File(path, "r") as fh:
                nw = fh.attrs.get("num_workers")
                if nw is None:
                    continue
                if want is None or int(nw) == want:
                    ok += 1
        except Exception:
            continue
    if want is None:
        # Nothing said how many ranks there should be, so "ok" here only means
        # the file opened and carries a num_workers attribute. Say so rather
        # than letting the ratio imply a check that did not happen.
        return "%d/%d (rank count unverified: no ntasks= and no hostlist.txt)" % (ok, len(found))
    return "%d/%d" % (ok, len(found))


def col_mpi_err(run_dir, meta):
    text = read(os.path.join(run_dir, "stderr.log"))
    if text is None:
        return na("no stderr.log")
    return str(text.count("MPI_ERR"))


def col_probe(run_dir, meta):
    text = read(os.path.join(run_dir, "stderr.log"))
    if text is None:
        return na("no stderr.log")
    hits = RE_PROBE.findall(text)
    if not hits:
        if meta.get("probe") == "1":
            return na("probe requested but no MPI-PROBE summary line: LD_PRELOAD did not take")
        return na("probe not enabled (P6_PROBE=0)")
    outstanding = sum(int(h[3]) for h in hits)
    overflow = sum(int(h[4]) for h in hits)
    zero_posted = sum(1 for h in hits if int(h[1]) == 0)
    want = expected_ranks(run_dir, meta)
    note = []
    if want is not None and len(hits) != want:
        note.append("%d/%d ranks reported" % (len(hits), want))
    if overflow:
        note.append("overflow=%d -- accounting incomplete" % overflow)
    if zero_posted:
        note.append("%d rank(s) posted=0" % zero_posted)
    s = str(outstanding)
    if note:
        s += " (" + "; ".join(note) + ")"
    return s


def solve_evals(run_dir):
    text = read(os.path.join(run_dir, "stdout.log"))
    if text is None:
        return None
    return [int(m) for m in RE_EVALS.findall(text)]


def col_evals(run_dir, meta):
    evals = solve_evals(run_dir)
    if evals is None:
        return na("no stdout.log"), na("no stdout.log")
    if not evals:
        return (na("no 'TOTAL EVALUATIONS' line in stdout.log"),
                na("no 'TOTAL EVALUATIONS' line in stdout.log"))
    return str(min(evals)), "%.1f" % (sum(evals) / float(len(evals)))


def col_target_hit(run_dir, meta):
    text = read(os.path.join(run_dir, "stdout.log"))
    if text is None:
        return na("no stdout.log")
    verdicts = RE_VTR.findall(text)
    if not verdicts:
        return na("no 'TOTAL TIME TO REACH VTR' line in stdout.log")
    hit = sum(1 for v in verdicts if "not reach" not in v)
    return "%d/%d" % (hit, len(verdicts))


def col_coop(run_dir, meta):
    logs = list(walk_run_files(run_dir, lambda fn: fn == "logfile_id0"))
    if not logs:
        return na("no logfile_id0 under run/")
    headers = 0
    total = 0
    matched = 0
    for path in logs:
        text = read(path) or ""
        headers += len(RE_COOP_HDR.findall(text))
        for _p, n in RE_COOP.findall(text):
            total += int(n)
            matched += 1
    if matched == 0:
        method = meta.get("method", "")
        if headers:
            return na("%d contribution header(s) but no 'PROCESOR n ---> m "
                      "submitted solutions' line" % headers)
        why = ("this method does not report contributions"
               if method not in COOPERATIVE_COUNTER_METHODS
               else "MISSING -- %s must report contributions" % method)
        return na(why)
    return "%d (%d counter lines over %d logfile_id0)" % (total, matched, len(logs))


def col_recv(run_dir, meta):
    per_slave = {}
    seen = 0
    for path in walk_run_files(run_dir, lambda fn: RE_LOGID.match(fn)):
        rank = int(RE_LOGID.match(os.path.basename(path)).group(1))
        if rank == 0:
            continue          # rank 0 is the master; it sends, it does not receive
        seen += 1
        text = read(path) or ""
        per_slave[rank] = per_slave.get(rank, 0) + len(RE_RECV.findall(text))
    if seen == 0:
        return na("no logfile_id<n>, n>=1, under run/")
    return ",".join("%d:%d" % (r, per_slave[r]) for r in sorted(per_slave))


def col_asan(run_dir, meta):
    text = read(os.path.join(run_dir, "stderr.log"))
    if text is None:
        return na("no stderr.log")
    n = text.count("ERROR: AddressSanitizer")
    if n == 0 and meta.get("asan") != "1" and "AddressSanitizer" not in text:
        return na("not an ASan build (meta.txt asan!=1)")
    return str(n)


def collect(run_dir):
    meta = read_meta(run_dir)
    emin, emean = col_evals(run_dir, meta)
    return {
        "run_dir": run_dir,
        "method": col_method(run_dir, meta),
        "layout": col_layout(run_dir, meta),
        "hosts_x_ranks": col_hosts_x_ranks(run_dir, meta),
        "rc": col_rc(run_dir, meta),
        "wall_s": col_wall(run_dir, meta),
        "results_h5": col_results_h5(run_dir, meta),
        "mpi_err": col_mpi_err(run_dir, meta),
        "probe_outstanding": col_probe(run_dir, meta),
        "evals_min": emin,
        "evals_mean": emean,
        "target_hit": col_target_hit(run_dir, meta),
        "coop_submitted": col_coop(run_dir, meta),
        "recv_per_slave": col_recv(run_dir, meta),
        "asan_errors": col_asan(run_dir, meta),
    }


def strict_problems(run_dir, row):
    """Return the reasons this row fails --strict ([] = it passes)."""
    bad = []
    if not os.path.isdir(run_dir):
        bad.append("run directory does not exist")
    elif not os.path.isfile(os.path.join(run_dir, "rc.txt")):
        bad.append("no rc.txt (the job never reached the end of the script)")
    for col in COLUMNS:
        value = str(row[col])
        if not value.startswith("n/a("):
            continue
        reason = value[4:-1] if value.endswith(")") else value[4:]
        if any(b in reason for b in BENIGN_NA):
            continue
        bad.append("%s = %s" % (col, value))
    return bad


# What makes a directory a run directory. rc.txt WAS the only test, and that is
# circular: rc.txt is the last thing job_parallel_matrix.sh writes, so a run
# that filled the quota, died on the node, or was killed by the wall never got
# one -- and the collector then did not list it at all. A row that says
# "rc = n/a" is a finding; a row that is simply absent from a 32-row matrix is
# not even a question. meta.txt is written BEFORE the launch and names the
# method and the layout, so it is the honest marker of "a run was set up here";
# stdout.log and the run/ directory catch a run whose meta.txt is missing too.
RUN_DIR_MARKERS = ("meta.txt", "rc.txt", "stdout.log", "stderr.log")


def is_run_dir(dirpath, dirnames, filenames):
    if any(m in filenames for m in RUN_DIR_MARKERS):
        return True
    # A launch that produced only solve output: run/ with something under it.
    return "run" in dirnames and os.path.isdir(os.path.join(dirpath, "run"))


def find_run_dirs(root):
    out = []
    for dirpath, dirnames, filenames in os.walk(root):
        if is_run_dir(dirpath, dirnames, filenames):
            out.append(dirpath)
            # The layout directory is the run; nothing below it is another run,
            # and run/p1/run01 holds solve output, not a row.
            dirnames[:] = []
    return sorted(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dirs", nargs="*", help="run directories (each holds rc.txt)")
    ap.add_argument("--root", help="walk this tree and collect every run directory")
    ap.add_argument("--csv", help="also write the table to this CSV file")
    ap.add_argument("--markdown", action="store_true",
                    help="print a markdown table instead of aligned columns")
    ap.add_argument("--strict", action="store_true",
                    help="exit 1 if a run directory is unreadable or any cell is "
                         "n/a for a reason other than a by-design gap (see BENIGN_NA)")
    args = ap.parse_args(argv)

    dirs = list(args.run_dirs)
    if args.root:
        dirs += find_run_dirs(args.root)
    if not dirs:
        ap.error("give at least one run directory, or --root")

    rows = [collect(d) for d in dirs]

    if args.markdown:
        print("| " + " | ".join(COLUMNS) + " |")
        print("|" + "|".join(["---"] * len(COLUMNS)) + "|")
        for r in rows:
            print("| " + " | ".join(str(r[c]) for c in COLUMNS) + " |")
    else:
        widths = {c: max(len(c), *(len(str(r[c])) for r in rows)) for c in COLUMNS}
        print("  ".join(c.ljust(widths[c]) for c in COLUMNS))
        print("  ".join("-" * widths[c] for c in COLUMNS))
        for r in rows:
            print("  ".join(str(r[c]).ljust(widths[c]) for c in COLUMNS))
        print()
        for r in rows:
            print("# %s" % r["run_dir"])

    if args.csv:
        import csv
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["run_dir"] + COLUMNS)
            w.writeheader()
            for r in rows:
                w.writerow(r)
        print("wrote %s" % args.csv, file=sys.stderr)

    if args.strict:
        failed = 0
        for run_dir, row in zip(dirs, rows):
            problems = strict_problems(run_dir, row)
            if problems:
                failed += 1
                print("STRICT FAIL %s" % run_dir, file=sys.stderr)
                for problem in problems:
                    print("    %s" % problem, file=sys.stderr)
        if failed:
            print("STRICT: %d of %d run(s) incomplete" % (failed, len(rows)),
                  file=sys.stderr)
            return 1
        print("STRICT: %d run(s), every column derived" % len(rows), file=sys.stderr)

    return 0


if __name__ == "__main__":
    sys.exit(main())
