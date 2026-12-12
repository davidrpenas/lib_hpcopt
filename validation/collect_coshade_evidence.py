#!/usr/bin/env python3
"""Collect the phase-11 COSHADE queue evidence into one Markdown report.

    module load cesga/2020 gcc python/3.10.8
    python3 validation/collect_coshade_evidence.py runs/coshade_<jobid>

Walks every results.h5 under the directory given, and for each one reads what
the run left behind: the run-wide best (`/global/fx`), each rank's own best
(`/worker_N/best/fx`), the settings telemetry (`/worker_N/settings/rows`, one
row per configuration that rank ran, with the adaptation action in column
`branch`) and the reception counters (`/worker_N/reception/*`).  A run whose
reception counters are all zero is a run whose cooperation never happened, so
they are reported per case and not only in total.

The B2 arms are then compared: coshade on the new binary against saCeSS on the
same binary, and against coshade on the pre-phase-11 binary.  The comparison is
a two-sided Mann-Whitney U on the final costs, through scipy.stats when scipy
imports and through the same statistic computed here when it does not -- the
gate python has scipy today and the login node it will be read on may not, and
a report that silently drops its only statistic is worse than one that says
which route it took.

The case of a results.h5 is the first path component under the root, which is
how validation/job_coshade_evidence.sh lays its output out
(runs/coshade_<jobid>/<case>/run/...).  A directory with results.h5 files and
no such structure -- a single block-1cc run, say -- still reports; the cases are
then just the directories the files sit in.
"""

import math
import os
import sys

try:
    import h5py
except ImportError:                                           # pragma: no cover
    sys.stderr.write("FATAL: h5py is not importable. "
                     "module load cesga/2020 gcc python/3.10.8\n")
    raise SystemExit(2)

try:
    from scipy.stats import mannwhitneyu as _scipy_mwu
    SCIPY = True
except ImportError:
    _scipy_mwu = None
    SCIPY = False

# The columns of /settings/rows, in order (docs/output_formats.md section 2).
BRANCH_COL = 2
BRANCH_NAME = {0: "initial draw", 1: "copy", 2: "fresh", 3: "random",
               4: "refuse", 5: "second request"}
RECV_KEYS = ("lineage", "worst", "discard", "sent")


# --------------------------------------------------------------------- read

def scalar(group, path):
    """The value at `path`, or None when the group was never written."""
    try:
        return group[path][()]
    except (KeyError, TypeError):
        return None


def read_run(path):
    """Everything one results.h5 says about a COSHADE run."""
    run = {"path": path, "global_fx": None, "workers": {}}
    with h5py.File(path, "r") as f:
        gfx = scalar(f, "global/fx")
        run["global_fx"] = None if gfx is None else float(gfx)
        for name in sorted(f.keys()):
            if not name.startswith("worker_"):
                continue
            try:
                idp = int(name.split("_", 1)[1])
            except ValueError:
                continue
            g = f[name]
            w = {"fx": None, "settings_rows": 0, "branches": {}, "reception": {}}
            fx = scalar(g, "best/fx")
            w["fx"] = None if fx is None else float(fx)
            if "settings" in g and "rows" in g["settings"]:
                rows = g["settings"]["rows"][()]
                w["settings_rows"] = int(rows.shape[0])
                for r in rows:
                    b = int(round(float(r[BRANCH_COL])))
                    w["branches"][b] = w["branches"].get(b, 0) + 1
            if "reception" in g:
                for k in RECV_KEYS:
                    v = scalar(g["reception"], k)
                    if v is not None:
                        w["reception"][k] = int(v)
            run["workers"][idp] = w
    return run


def collect(root):
    """(case name, run dict) for every results.h5 under root, sorted."""
    found = []
    for dirpath, _dirnames, filenames in os.walk(root):
        if "results.h5" not in filenames:
            continue
        full = os.path.join(dirpath, "results.h5")
        rel = os.path.relpath(dirpath, root)
        case = rel.split(os.sep)[0] if rel not in (".", "") else os.path.basename(
            os.path.abspath(root))
        try:
            found.append((case, read_run(full)))
        except OSError as exc:
            sys.stderr.write("WARNING: %s could not be read: %s\n" % (full, exc))
    found.sort(key=lambda cr: (cr[0], cr[1]["path"]))
    return found


# ---------------------------------------------------------------- statistics

def rank_sum_mwu(a, b):
    """Two-sided Mann-Whitney U with the normal approximation, tie corrected.

    The same statistic scipy computes with method="asymptotic": midranks over
    the pooled sample, U from the rank sum of `a`, and the tie correction on the
    variance.  Returns (U, p).  With no variance left (every value identical)
    the p-value is 1.0 -- there is nothing to distinguish.
    """
    n1, n2 = len(a), len(b)
    if n1 == 0 or n2 == 0:
        return float("nan"), float("nan")
    pooled = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    ranks = [0.0] * len(pooled)
    ties = []
    i = 0
    while i < len(pooled):
        j = i
        while j + 1 < len(pooled) and pooled[j + 1][0] == pooled[i][0]:
            j += 1
        midrank = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[k] = midrank
        ties.append(j - i + 1)
        i = j + 1
    r1 = sum(r for r, (_v, g) in zip(ranks, pooled) if g == 0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    n = n1 + n2
    mu = n1 * n2 / 2.0
    tie_term = sum(t ** 3 - t for t in ties)
    var = n1 * n2 / 12.0 * ((n + 1) - tie_term / float(n * (n - 1))) if n > 1 else 0.0
    if var <= 0.0:
        return u1, 1.0
    # Continuity correction, as scipy's asymptotic route applies it.
    z = (abs(u1 - mu) - 0.5) / math.sqrt(var)
    if z < 0.0:
        z = 0.0
    p = math.erfc(z / math.sqrt(2.0))
    return u1, min(1.0, p)


def compare(a, b):
    """(U, p, route) for the two samples."""
    if not a or not b:
        return float("nan"), float("nan"), "no data"
    if SCIPY:
        res = _scipy_mwu(a, b, alternative="two-sided")
        return float(res.statistic), float(res.pvalue), "scipy.stats.mannwhitneyu"
    u, p = rank_sum_mwu(a, b)
    return u, p, "rank sum computed here (scipy absent)"


# -------------------------------------------------------------------- report

def fmt(v, spec="%.6g"):
    if v is None:
        return "-"
    if isinstance(v, float) and math.isnan(v):
        return "nan"
    return spec % v


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return None
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2.0


def main(argv):
    if len(argv) != 2:
        sys.stderr.write("usage: collect_coshade_evidence.py <run directory>\n")
        return 2
    root = argv[1]
    if not os.path.isdir(root):
        sys.stderr.write("FATAL: %s is not a directory\n" % root)
        return 2

    runs = collect(root)
    if not runs:
        sys.stderr.write("FATAL: no results.h5 under %s\n" % root)
        return 1

    print("# COSHADE queue evidence")
    print()
    print("Root: `%s`" % os.path.abspath(root))
    print()
    print("%d `results.h5` over %d case(s). Mann-Whitney route: %s."
          % (len(runs), len(set(c for c, _ in runs)),
             "scipy.stats" if SCIPY else "computed here"))
    print()

    # ---- per solve ----------------------------------------------------
    print("## Solves")
    print()
    print("| case | results.h5 | global fx | workers | settings rows | branches "
          "| recv lineage/worst/discard | sent |")
    print("|---|---|---|---|---|---|---|---|")
    per_case = {}
    for case, run in runs:
        ws = run["workers"]
        rows = sum(w["settings_rows"] for w in ws.values())
        branches = {}
        for w in ws.values():
            for b, n in w["branches"].items():
                branches[b] = branches.get(b, 0) + n
        btxt = ", ".join("%s:%d" % (BRANCH_NAME.get(b, str(b)), n)
                         for b, n in sorted(branches.items())) or "-"
        tot = dict((k, 0) for k in RECV_KEYS)
        have_recv = False
        for w in ws.values():
            if w["reception"]:
                have_recv = True
                for k in RECV_KEYS:
                    tot[k] += w["reception"].get(k, 0)
        rtxt = ("%d/%d/%d" % (tot["lineage"], tot["worst"], tot["discard"])
                if have_recv else "-")
        print("| %s | `%s` | %s | %d | %d | %s | %s | %s |"
              % (case, os.path.relpath(run["path"], root), fmt(run["global_fx"]),
                 len(ws), rows, btxt, rtxt,
                 str(tot["sent"]) if have_recv else "-"))
        per_case.setdefault(case, []).append(run)
    print()

    # ---- per worker ---------------------------------------------------
    print("## Workers")
    print()
    print("| case | results.h5 | rank | best fx | settings rows | branches "
          "| lineage | worst | discard | sent |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    silent = []
    for case, run in runs:
        for idp in sorted(run["workers"]):
            w = run["workers"][idp]
            btxt = ", ".join("%s:%d" % (BRANCH_NAME.get(b, str(b)), n)
                             for b, n in sorted(w["branches"].items())) or "-"
            r = w["reception"]
            print("| %s | `%s` | %d | %s | %d | %s | %s | %s | %s | %s |"
                  % (case, os.path.relpath(run["path"], root), idp, fmt(w["fx"]),
                     w["settings_rows"], btxt,
                     r.get("lineage", "-"), r.get("worst", "-"),
                     r.get("discard", "-"), r.get("sent", "-")))
            # Rank 0 is the master: it draws a configuration and receives
            # nothing, so it is not expected to carry a reception group.
            if idp != 0 and r and (r.get("lineage", 0) + r.get("worst", 0)
                                   + r.get("discard", 0) + r.get("sent", 0)) == 0:
                silent.append((case, os.path.relpath(run["path"], root), idp))
    print()
    if silent:
        print("**Workers whose reception counters are all zero** (the "
              "cooperation never reached them):")
        print()
        for case, rel, idp in silent:
            print("- %s, `%s`, rank %d" % (case, rel, idp))
        print()
    else:
        print("Every worker that recorded a reception group has a non-zero "
              "counter.")
        print()

    # ---- adaptation ---------------------------------------------------
    adapted = sum(1 for _c, r in runs
                  for w in r["workers"].values()
                  if any(b != 0 for b in w["branches"]))
    print("Ranks that adopted at least one configuration after their initial "
          "draw: **%d**." % adapted)
    print()

    # ---- B2 comparison ------------------------------------------------
    arms = {}
    for case, run in runs:
        for prefix, arm in (("b2_coshade_new_", "coshade (new)"),
                            ("b2_coshade_old_", "coshade (pre-phase-11)"),
                            ("b2_sacess_", "saCeSS")):
            if case.startswith(prefix) and run["global_fx"] is not None:
                arms.setdefault(arm, []).append(run["global_fx"])
    if arms:
        print("## AMIGO B2 -- final cost by arm")
        print()
        print("| arm | n | min | median | max |")
        print("|---|---|---|---|---|")
        for arm in ("coshade (new)", "coshade (pre-phase-11)", "saCeSS"):
            xs = arms.get(arm, [])
            if not xs:
                continue
            print("| %s | %d | %s | %s | %s |"
                  % (arm, len(xs), fmt(min(xs)), fmt(median(xs)), fmt(max(xs))))
        print()
        new = arms.get("coshade (new)", [])
        print("| comparison | U | p (two-sided) | route |")
        print("|---|---|---|---|")
        for other in ("saCeSS", "coshade (pre-phase-11)"):
            xs = arms.get(other, [])
            if not new or not xs:
                continue
            u, p, route = compare(new, xs)
            print("| coshade (new) vs %s | %s | %s | %s |"
                  % (other, fmt(u), fmt(p, "%.4g"), route))
        print()
        print("Lower is better: these are final costs. The success criterion "
              "is no regression against the pre-phase-11 coshade, "
              "so what has to hold is that the new arm is not worse -- a large "
              "p is the expected outcome there, not a small one.")
        print()
    else:
        print("No AMIGO B2 arms under this root; the comparison is skipped.")
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
