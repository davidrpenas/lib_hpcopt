#!/usr/bin/env python3
"""collect_fidesc_compare.py RUNFOLDER [--maxtime S] [--no-anytime] -- the comparison tables of fides-cpp against fidesc.

Reads what
validation/job_fidesc_compare.sh wrote under RUNFOLDER:
  nist/lsnist.txt              one line per --localsolve-nist search (nist mode)
  runs/<case>/status           one folder per ScatterSearch run (ss mode), with
  runs/<case>/stdout.log, stderr.log and run/<output dir>/results.h5
and writes
  RUNFOLDER/table_nist.tsv     one row per search
  RUNFOLDER/table_runs.tsv     one row per run
  RUNFOLDER/tables.md          tables T1-T5 (also on stdout)
Each run's anytime record is checked with validation/check_anytime.py --maxtime S
--stdout <run>/stdout.log (its output in runs/<case>/anytime_check.txt), unless
--no-anytime. Run from the tree root with the gate python, which has h5py:
  module purge; module load cesga/2020 gcc python/3.10.8

The per-run metrics are those of the earlier fides-cpp measurement campaign plus the
local searches' own lines: "fides gn=..." (fides-cpp) and "fidesc gn=..." (fidesc),
"<solver> gn=<0|1> exit=<code> (<name>) fval=<f> niter=<n> local_evals=<n>[ budget_exhausted=1]".
The value at the limit is the best of the anytime record with time <= S.

Comparison rule (T4): fidesc is BETTER on a (problem, space, seed) when its value at
the limit is below the reference's by more than 10 % of |reference| + 1e-12, WORSE when
above by more than that, ON PAR otherwise -- the "within 10 %" rule of that campaign.
"""
import argparse
import glob
import os
import re
import statistics
import subprocess
import sys

CASE = re.compile(r"^(?P<p>[A-Z0-9]+)_(?P<sv>fidesc\.gn|fides\.gn|fidesc|fides)_s(?P<seed>\d+)_(?P<sp>n|log)$")
LS = re.compile(r"^(?P<who>fidesc?) gn=(?P<gn>[01]) exit=(?P<code>-?\d+) \((?P<name>[^)]*)\) fval=(?P<fval>\S+) "
                r"niter=(?P<niter>\d+) local_evals=(?P<evals>\d+)(?P<be> budget_exhausted=1)?")
IN = re.compile(r"Call to local solver\. Input Fx:\s*(\S+)")
OUT = re.compile(r"Stop local solver\. Output Fx:\s*(\S+)")
ERR = re.compile(r"ERROR\[\d+\]")
DOCUMENTED = {1, 2, 3, -1, -2, -3, -4, -5, -6, -7}
PAIRS = (("fides", "fidesc"), ("fides.gn", "fidesc.gn"))
SOLVERS = ("fides", "fidesc", "fides.gn", "fidesc.gn")
SPACES = (("n", "natural"), ("log", "log variant"))


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def read(path):
    return open(path, errors="replace").read() if os.path.exists(path) else ""


def nist_rows(folder):
    rows = []
    path = os.path.join(folder, "nist", "lsnist.txt")
    if not os.path.exists(path):
        return rows
    for line in open(path):
        head, _, tail = line.rstrip("\n").partition(" | ")
        kv = dict(t.split("=", 1) for t in head.split()[1:] if "=" in t)
        m = LS.match(tail.strip())
        rows.append({
            "id": kv.get("id", "?"), "name": kv.get("name", "?"), "solver": kv.get("solver", "?"),
            "start": kv.get("start", "?"), "space": "log" if kv.get("log") == "1" else "n",
            "f": kv.get("f", "?"), "lre": kv.get("lre", "?"), "reached": kv.get("reached", "0"),
            "evals": kv.get("evals", "?"), "time": kv.get("time", "?"), "rc": kv.get("rc", "?"),
            "wall": kv.get("wall", "?"),
            "code": m.group("code") if m else "?", "exit": m.group("name") if m else "-",
            "missing": "MISSING" in head,
        })
    return rows


def at_limit_from_h5(h5path, maxt):
    import h5py
    with h5py.File(h5path, "r") as f:
        g = f["global"]
        tt = float(g["totaltime"][()])
        ne = int(g["n_eval"][()])
        fx = float(g["fx"][()])
        best = None
        for w in f:
            if w.startswith("worker_") and "anytime" in f[w]:
                a = f[w]["anytime"]
                for t, v in zip(a["time"][()], a["fx"][()]):
                    if t <= maxt and (best is None or v < best):
                        best = float(v)
    return tt, ne, fx, best


def run_rows(folder, maxt, anytime):
    rows = []
    for d in sorted(glob.glob(os.path.join(folder, "runs", "*"))):
        if not os.path.isdir(d):
            continue
        case = os.path.basename(d)
        cm = CASE.match(case)
        st = read(os.path.join(d, "status"))
        so = read(os.path.join(d, "stdout.log"))
        se = read(os.path.join(d, "stderr.log"))
        rc = re.search(r"rc=(\d+)", st)
        wall = re.search(r"wall=([0-9.]+)", st)
        errs = sorted(set(ERR.findall(so + se)))
        ins = [num(m.group(1)) for m in IN.finditer(so)]
        outs = [m.group(1) for m in OUT.finditer(so)]
        improved = sum(1 for a, b in zip(ins, outs)
                       if not b.startswith("*") and a is not None and num(b) is not None and num(b) < a)
        codes, ls_evals, ls_niter, be, bad = {}, 0, 0, 0, 0
        for line in so.splitlines():
            m = LS.match(line)
            if m:
                key = "%s:%s" % (m.group("code"), m.group("name"))
                codes[key] = codes.get(key, 0) + 1
                ls_evals += int(m.group("evals"))
                ls_niter += int(m.group("niter"))
                be += 1 if m.group("be") else 0
                bad += 0 if int(m.group("code")) in DOCUMENTED else 1
        tt = ne = fx = lim = None
        h5s = glob.glob(os.path.join(d, "run", "**", "results.h5"), recursive=True)
        if h5s:
            try:
                tt, ne, fx, lim = at_limit_from_h5(h5s[0], maxt)
            except Exception:  # a run killed before its merge
                tt = None
        av = "-"
        if anytime and h5s:
            out = os.path.join(d, "anytime_check.txt")
            r = subprocess.run([sys.executable, "validation/check_anytime.py", os.path.dirname(h5s[0]),
                                "--stdout", os.path.join(d, "stdout.log"), "--maxtime", str(maxt)],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
            open(out, "w").write(r.stdout)
            av = "ok" if r.returncode == 0 else "FAIL"
        rows.append({
            "case": case, "problem": cm.group("p") if cm else "?", "solver": cm.group("sv") if cm else "?",
            "seed": cm.group("seed") if cm else "?", "space": cm.group("sp") if cm else "?",
            "rc": rc.group(1) if rc else "?", "wall": wall.group(1) if wall else "?",
            "err": ",".join(errs) or "-", "box": "1" if "ERROR[60]" in errs else "0",
            "totaltime": tt, "over": (tt - maxt) if tt is not None else None, "n_eval": ne, "fx": fx,
            "at_limit": lim, "n_ls": len(ins), "n_improved": improved, "n_lines": sum(codes.values()),
            "codes": ",".join("%s=%d" % kv for kv in sorted(codes.items())) or "-",
            "ls_evals": ls_evals, "ls_niter": ls_niter, "budget_exhausted": be, "undocumented": bad,
            "anytime": av,
        })
    return rows


def fmt(v, spec="%.6g"):
    return "?" if v is None else (spec % v if isinstance(v, float) else str(v))


def write_tsv(path, rows, cols):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")


def verdict(new, old):
    if new is None or old is None:
        return "missing"
    margin = 0.1 * abs(old) + 1e-12
    if new < old - margin:
        return "better"
    if new > old + margin:
        return "worse"
    return "par"


def tables(nist, runs):
    md = []
    # T1 -- NIST, per solver and space
    md += ["### T1. NIST StRD: 27 problems x 2 official start points, per solver and space", "",
           "| solver | space | documented end | reached | median evals | total search time (s) | exits |",
           "|---|---|---|---|---|---|---|"]
    for sv in SOLVERS:
        for sp, spn in SPACES:
            rs = [r for r in nist if r["solver"] == sv and r["space"] == sp]
            if not rs:
                continue
            doc = sum(1 for r in rs if not r["missing"] and r["rc"] == "0" and num(r["code"]) is not None
                      and int(r["code"]) in DOCUMENTED)
            rea = sum(1 for r in rs if r["reached"] == "1")
            ev = [num(r["evals"]) for r in rs if num(r["evals"]) is not None]
            tm = sum(num(r["time"]) or 0.0 for r in rs)
            ex = {}
            for r in rs:
                ex[r["exit"]] = ex.get(r["exit"], 0) + 1
            md.append("| %s | %s | %d/%d | %d/%d | %s | %.2f | %s |" % (
                sv, spn, doc, len(rs), rea, len(rs), fmt(statistics.median(ev)) if ev else "?", tm,
                ", ".join("%s %d" % kv for kv in sorted(ex.items()))))
    # T2 -- NIST pairs
    md += ["", "### T2. NIST StRD: fidesc against fides-cpp, search by search", "",
           "| pair | space | both reach | only fides-cpp | only fidesc | neither | median evals fidesc/fides-cpp (both reach) |",
           "|---|---|---|---|---|---|---|"]
    for old, new in PAIRS:
        for sp, spn in SPACES:
            idx = {(r["id"], r["start"]): r for r in nist if r["solver"] == old and r["space"] == sp}
            jdx = {(r["id"], r["start"]): r for r in nist if r["solver"] == new and r["space"] == sp}
            keys = sorted(set(idx) & set(jdx))
            if not keys:
                continue
            both = only_o = only_n = neither = 0
            ratios = []
            for k in keys:
                a, b = idx[k]["reached"] == "1", jdx[k]["reached"] == "1"
                both += a and b
                only_o += a and not b
                only_n += b and not a
                neither += not a and not b
                eo, en = num(idx[k]["evals"]), num(jdx[k]["evals"])
                if a and b and eo and en is not None:
                    ratios.append(en / eo)
            md.append("| %s vs %s | %s | %d | %d | %d | %d | %s |" % (
                old, new, spn, both, only_o, only_n, neither,
                "%.2f" % statistics.median(ratios) if ratios else "?"))
    # T3 -- ScatterSearch runs, per problem, space and solver
    md += ["", "### T3. ScatterSearch + local solver, 600 s: value at the limit per seed", "",
           "| problem | space | solver | seed 20260901 | seed 20260902 | max over (s) | local searches (improving) | local evals | exits |",
           "|---|---|---|---|---|---|---|---|---|"]
    probs = []
    for r in runs:
        if r["problem"] not in probs:
            probs.append(r["problem"])
    for p in probs:
        for sp, spn in SPACES:
            for sv in SOLVERS:
                rs = {r["seed"]: r for r in runs if r["problem"] == p and r["space"] == sp and r["solver"] == sv}
                if not rs:
                    continue
                s1, s2 = rs.get("20260901"), rs.get("20260902")
                overs = [r["over"] for r in rs.values() if r["over"] is not None]
                codes = {}
                for r in rs.values():
                    for kv in r["codes"].split(","):
                        if "=" in kv:
                            k, v = kv.rsplit("=", 1)
                            codes[k] = codes.get(k, 0) + int(v)
                md.append("| %s | %s | %s | %s | %s | %s | %d (%d) | %d | %s |" % (
                    p, spn, sv, fmt(s1["at_limit"]) if s1 else "-", fmt(s2["at_limit"]) if s2 else "-",
                    "%.1f" % max(overs) if overs else "?", sum(r["n_ls"] for r in rs.values()),
                    sum(r["n_improved"] for r in rs.values()), sum(r["ls_evals"] for r in rs.values()),
                    ", ".join("%s %d" % kv for kv in sorted(codes.items())) or "-"))
    # T4 -- verdicts per pair
    md += ["", "### T4. fidesc against fides-cpp at the limit (within 10 % = on par)", "",
           "| pair | space | fidesc better | on par | fidesc worse | missing | cases where fidesc is worse |",
           "|---|---|---|---|---|---|---|"]
    for old, new in PAIRS:
        for sp, spn in SPACES:
            cnt = {"better": 0, "par": 0, "worse": 0, "missing": 0}
            worse = []
            for p in probs:
                for seed in ("20260901", "20260902"):
                    o = [r for r in runs if (r["problem"], r["space"], r["seed"], r["solver"]) == (p, sp, seed, old)]
                    n = [r for r in runs if (r["problem"], r["space"], r["seed"], r["solver"]) == (p, sp, seed, new)]
                    v = verdict(n[0]["at_limit"] if n else None, o[0]["at_limit"] if o else None)
                    cnt[v] += 1
                    if v == "worse":
                        worse.append("%s s%s" % (p, seed[-2:]))
            md.append("| %s vs %s | %s | %d | %d | %d | %d | %s |" % (
                old, new, spn, cnt["better"], cnt["par"], cnt["worse"], cnt["missing"], ", ".join(worse) or "-"))
    # T5 -- hygiene
    md += ["", "### T5. Run hygiene per solver (144 runs, 36 per solver)", "",
           "| solver | runs | rc != 0 | runs with ERROR | box violations | max over (s) | anytime FAIL | undocumented exits | budget_exhausted ends |",
           "|---|---|---|---|---|---|---|---|---|"]
    for sv in SOLVERS:
        rs = [r for r in runs if r["solver"] == sv]
        if not rs:
            continue
        overs = [r["over"] for r in rs if r["over"] is not None]
        md.append("| %s | %d | %d | %d | %d | %s | %d | %d | %d |" % (
            sv, len(rs), sum(1 for r in rs if r["rc"] != "0"), sum(1 for r in rs if r["err"] != "-"),
            sum(1 for r in rs if r["box"] == "1"), "%.1f" % max(overs) if overs else "?",
            sum(1 for r in rs if r["anytime"] == "FAIL"), sum(r["undocumented"] for r in rs),
            sum(r["budget_exhausted"] for r in rs)))
    return "\n".join(md) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("--maxtime", type=float, default=600.0)
    ap.add_argument("--no-anytime", action="store_true")
    a = ap.parse_args()
    if not os.path.exists("validation/check_anytime.py"):
        print("FATAL: run from the tree root (validation/check_anytime.py)", file=sys.stderr)
        return 2
    nist = nist_rows(a.folder)
    runs = run_rows(a.folder, a.maxtime, not a.no_anytime)
    write_tsv(os.path.join(a.folder, "table_nist.tsv"), nist,
              ["id", "name", "solver", "start", "space", "f", "lre", "reached", "evals", "time", "wall", "rc",
               "code", "exit"])
    write_tsv(os.path.join(a.folder, "table_runs.tsv"), runs,
              ["case", "problem", "solver", "seed", "space", "rc", "wall", "err", "box", "totaltime", "over",
               "n_eval", "fx", "at_limit", "n_ls", "n_improved", "n_lines", "codes", "ls_evals", "ls_niter",
               "budget_exhausted", "undocumented", "anytime"])
    md = tables(nist, runs)
    open(os.path.join(a.folder, "tables.md"), "w").write(md)
    sys.stdout.write(md)
    print("%d NIST searches, %d runs collected" % (len(nist), len(runs)), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
