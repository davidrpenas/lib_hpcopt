#!/usr/bin/env python3
"""Collector for the CMA-ES initial-step A/B (task 2.13).

Reads the run trees written by validation/job_cmaes_sigma.sh (VEP P1, three
rules x three seeds) and validation/job_cmaes_sigma_bbob.sh (BBOB f1/f15, three
rules x two seeds) and prints one row per cell plus a per-rule summary.

Every number is read the way validation/collect_phase2_smoke.py reads it, so
the rows are directly comparable with the task-2.8 table:

  LS, impr%, kept%, med.impr   the LS_AUDIT CSV (one row per entry/exit pair of
                               the local search, written by improvelocalsolver_)
  evals/LS                     printlsendlog in the run logfiles, which is the
                               only place the evaluations of ONE local search
                               are recorded, and is gated on <iterprint> 1
  final cost                   the "f(x)=" lines of stdout.log

Two columns are new, and both come from the line callcmaes_ now prints once per
local search ("CMA-ES done: sigma_rule=... stop: ..."):

  rule seen    which rule the binary really used, so a cell cannot be
               attributed to a rule whose env var never reached the ranks
  stop         how the searches ended, which is the question the evaluation
               counts alone cannot answer: a search that spends the whole
               <evalmax> has no convergence test that fires, and one that stops
               on TolFun/TolX has.
  ran, noop    local searches that took at least one GENERATION, and those that
               did not. Past maxtime - LS_T_SAFETY the guard answers "stop" at
               generation 0 and callcmaes_ hands the point straight back, while
               improvelocalsolver_ records the search all the same -- 45 % of
               the rows in this campaign. impr/ran is the improvement fraction
               over the searches that ran, which is the figure the document
               quotes; impr% over all rows is kept beside it because that is
               the basis the task-2.8 table used.

TWO SOURCES, TWO COUNTS. LS is the number of CSV rows; noop and ran come from
the "CMA-ES done" lines, and the two totals need not agree -- the last search
of a run can print its line and have its row written into a file the job is
already finishing with (range4__s12345 replicate 2: 25 done lines against 23
rows). Each column below says which source it used, and the summary prints both
totals rather than one derived from the other.

Usage: python3 validation/collect_cmaes_sigma.py [BASE_DIR] [--bbob]
"""
import collections
import csv
import glob
import os
import re
import statistics
import sys

# The run folder written by job_cmaes_sigma*.sh; no default, it is the
# first argument or $CMAES_SIGMA_DIR.
RUN_DIR_ENV = "CMAES_SIGMA_DIR"

RULES = ["range4", "range10", "local"]


def read_status(d):
    st = {}
    try:
        for line in open(os.path.join(d, "status.txt")):
            if "=" in line:
                k, v = line.strip().split("=", 1)
                st[k] = v
    except OSError:
        pass
    return st


def read_rows(d):
    rows = []
    for f in sorted(glob.glob(os.path.join(d, "ls.rank*.csv"))):
        try:
            rows += list(csv.DictReader(open(f)))
        except Exception:
            pass
    return rows


def evals_per_search(d):
    out = []
    for root, _dirs, files in os.walk(os.path.join(d, "run")):
        for fn in files:
            if not fn.startswith("logfile"):
                continue
            try:
                txt = open(os.path.join(root, fn), errors="replace").read()
            except OSError:
                continue
            out += [int(m) for m in
                    re.findall(r"LOCAL SOLVER - OUTPUT:.*?- (\d+) evals", txt)]
    return out


def final_cost(d, rows):
    try:
        txt = open(os.path.join(d, "stdout.log"), errors="replace").read()
    except OSError:
        txt = ""
    vals = [float(v) for v in
            re.findall(r"f\(x\)=(-?[\d.]+(?:[eE][-+]?\d+)?)", txt)]
    if vals:
        return min(vals)
    outs = []
    for r in rows:
        try:
            outs.append(float(r["f_out"]))
        except (KeyError, TypeError, ValueError):
            pass
    return min(outs) if outs else float("nan")


def fbest(d):
    """The benchmark's own final line, for the BBOB cells.

    A BBOB run ends with
      "f-1 DIM 10 fbest: <f> < ftarget <t> numevals (<n>) -- time VTR -> ..."
    and THAT is the cost to compare, not the minimum of the "f(x)=" lines the
    VEP table uses: on BBOB the "f(x)=" lines of a cooperative run include the
    values of ranks that were still exploring, so their minimum can sit below
    the reported best. Returns (fbest, ftarget, numevals, reached).
    """
    try:
        txt = open(os.path.join(d, "stdout.log"), errors="replace").read()
    except OSError:
        return None
    m = re.findall(
        r"fbest:\s*(-?[\d.eE+-]+)\s*<\s*ftarget\s*(-?[\d.eE+-]+)\s*"
        r"numevals\s*\((\d+)\).*?time VTR -> (\S+)", txt)
    if not m:
        return None
    f, t, n, vtr = m[-1]
    return float(f), float(t), int(n), vtr != "not"


def done_lines(d):
    """The per-search line callcmaes_ prints.

    (rule, sigma0, generations, stop reason). `generations` is what says
    whether the search ran at all: the initial point is evaluated before the
    generation loop, so a search the budget guard stopped at its first question
    reports gens=0 and evals=1 and measured nothing.
    """
    try:
        txt = open(os.path.join(d, "stdout.log"), errors="replace").read()
    except OSError:
        return []
    return re.findall(
        r"CMA-ES done: sigma_rule=(\S+) sigma0=(\S+) .*?gens=(\d+) "
        r".*?stop: (.*)", txt)


def cell(d):
    st = read_status(d)
    rows = read_rows(d)
    ls = len(rows)
    imp = [r for r in rows if r.get("improved") == "1"]
    rel = []
    for r in imp:
        try:
            rel.append(abs(float(r["rel_improv"])))
        except (KeyError, TypeError, ValueError):
            pass
    kept = 0
    for r in rows:
        if r.get("improved") == "1":
            continue
        try:
            if abs(float(r["rel_improv"])) <= 1e-12:
                kept += 1
        except (KeyError, TypeError, ValueError):
            pass
    ev = evals_per_search(d)
    dl = done_lines(d)
    seen = sorted(set(r for r, _s, _g, _t in dl))
    stops = collections.Counter(
        t.strip().split(":")[0].strip() or "maxevals" for _r, _s, _g, t in dl)
    # From the done lines, not from the CSV: only the done line carries the
    # generation count. See the two-sources note in the module docstring.
    noop = sum(1 for _r, _s, g, _t in dl if int(g) == 0)
    ran = len(dl) - noop
    return {
        "st": st, "ls": ls, "n_imp": len(imp),
        "pct": (100.0 * len(imp) / ls) if ls else 0.0,
        "noop": noop, "ran": ran,
        "pct_ran": (100.0 * len(imp) / ran) if ran else None,
        "kept_pct": (100.0 * kept / ls) if ls else 0.0,
        "med_rel": statistics.median(rel) if rel else None,
        "med_ev": statistics.median(ev) if ev else None,
        "max_ev": max(ev) if ev else None,
        "cost": final_cost(d, rows),
        "fbest": fbest(d),
        "sigma0": dl[0][1] if dl else "n/a",
        "seen": ",".join(seen) if seen else "NONE",
        "stops": stops, "n_done": len(dl),
    }


def fmt(v, spec="%.4g"):
    return "n/a" if v is None else spec % v


def table(base, keyfn, header):
    labels = sorted(s for s in os.listdir(base)
                    if os.path.isdir(os.path.join(base, s)))
    print("base: %s" % base)
    print("%-22s %3s %5s %5s %5s %7s %8s %6s %9s %9s %9s %14s %8s %-9s %s" % (
        header, "rc", "LS", "ran", "noop", "impr%", "impr/ran", "kept%",
        "med.impr", "ev/LS", "ev max", "final cost", "sigma0", "rule seen",
        "wall"))
    print("-" * 156)
    cells = {}
    for s in labels:
        c = cell(os.path.join(base, s))
        cells[s] = c
        print("%-22s %3s %5d %5d %5d %6.1f%% %7s %5.1f%% %9s %9s %9s %14.6g %8s %-9s %s" % (
            s, c["st"].get("rc", "?"), c["ls"], c["ran"], c["noop"],
            c["pct"],
            "n/a" if c["pct_ran"] is None else "%.1f%%" % c["pct_ran"],
            c["kept_pct"],
            fmt(c["med_rel"], "%.3f"), fmt(c["med_ev"], "%.0f"),
            fmt(c["max_ev"], "%.0f"), c["cost"], c["sigma0"], c["seen"],
            c["st"].get("wall", "?")))
        if c["seen"] not in ("NONE",) and c["st"].get("rule") \
                and c["seen"] != c["st"]["rule"]:
            print("   !! cell labelled %s but the binary used %s"
                  % (c["st"]["rule"], c["seen"]))

    print()
    print("how the local searches ended (per cell, from the CMA-ES done line)")
    for s in labels:
        c = cells[s]
        tot = c["n_done"] or 1
        parts = ", ".join("%s %d (%.0f%%)" % (k, v, 100.0 * v / tot)
                          for k, v in c["stops"].most_common())
        print("  %-22s %d searches: %s" % (s, c["n_done"], parts or "n/a"))
    return cells


def summarise(cells, keyfn, what):
    print()
    print("per %s (median over the cells)" % what)
    print("%-10s %5s %6s %6s %8s %9s %8s %14s %14s" % (
        what, "cells", "LS", "ran", "noop", "impr/ran", "ev/LS",
        "cost median", "cost worst"))
    print("-" * 92)
    by = collections.defaultdict(list)
    for s, c in cells.items():
        by[keyfn(s, c)].append(c)
    for k in RULES:
        cs = by.get(k)
        if not cs:
            continue
        costs = sorted(c["cost"] for c in cs)
        ls_tot = sum(c["ls"] for c in cs)
        ran_tot = sum(c["ran"] for c in cs)
        noop_tot = sum(c["noop"] for c in cs)
        imp_tot = sum(c["n_imp"] for c in cs)
        # Pooled over the cells, and over the searches that ran. The row says
        # both totals so the gap between the CSV rows and the done lines is
        # visible rather than hidden inside a percentage.
        print("%-10s %5d %6d %6d %8d %8s %8s %14.6g %14.6g" % (
            k, len(cs), ls_tot, ran_tot, noop_tot,
            ("%.1f%%" % (100.0 * imp_tot / ran_tot)) if ran_tot else "n/a",
            fmt(statistics.median(c["med_ev"] for c in cs
                                  if c["med_ev"] is not None), "%.0f"),
            statistics.median(costs), costs[-1]))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    bbob = "--bbob" in sys.argv
    base = args[0] if args else os.environ.get(RUN_DIR_ENV)
    if not base:
        sys.exit("usage: collect_cmaes_sigma.py [--bbob] RUN_DIR (or set %s)"
                 % RUN_DIR_ENV)
    cells = table(base, None, "label")
    summarise(cells, lambda s, c: c["st"].get("rule", "?"),
              "rule")
    if bbob:
        print()
        print("the benchmark's own verdict per cell "
              "(fbest, its declared target, evaluations spent)")
        for s in sorted(cells):
            fb = cells[s]["fbest"]
            if fb is None:
                print("  %-22s no fbest line" % s)
                continue
            print("  %-22s fbest %18.10f  target %18.10f  %s  "
                  "numevals %6d  gap %.3e"
                  % (s, fb[0], fb[1], "REACHED  " if fb[3] else "not reached",
                     fb[2], fb[0] - fb[1]))

        print()
        print("per function and rule (fbest; lower is better)")
        by = {}
        for s, c in cells.items():
            if c["fbest"] is not None:
                by[(c["st"].get("fid", "?"), c["st"].get("rule", "?"),
                    c["st"].get("seed", "?"))] = c["fbest"][0]
        fids = sorted(set(k[0] for k in by), key=lambda v: int(v))
        seeds = sorted(set(k[2] for k in by))
        print("%-6s %-9s %s" % ("f", "rule",
                                " ".join("%-24s" % ("seed " + x)
                                         for x in seeds)))
        for f in fids:
            base = {}
            for x in seeds:
                if (f, "range4", x) in by:
                    base[x] = by[(f, "range4", x)]
            for r in RULES:
                cols = []
                for x in seeds:
                    if (f, r, x) not in by:
                        cols.append("%-24s" % "n/a")
                        continue
                    v = by[(f, r, x)]
                    mark = ""
                    if r != "range4" and x in base:
                        b = base[x]
                        # A relative 1e-12 is the floor of what a reported
                        # fbest can distinguish; below it the two cells found
                        # the same point and "WORSE" would be noise.
                        if abs(v - b) <= 1e-12 * (1.0 + abs(b)):
                            mark = "  same"
                        elif v > b:
                            mark = " WORSE"
                        else:
                            mark = " better"
                    cols.append("%-24s" % ("%.14g%s" % (v, mark)))
                print("%-6s %-9s %s" % ("f" + f, r, " ".join(cols)))


if __name__ == "__main__":
    main()
