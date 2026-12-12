#!/usr/bin/env python3
"""Collector for the phase-2 local-solver smoke (task 2.8).

Reads the run tree written by validation/job_phase2_smoke.sh and prints one row
per array task: return code, how many local searches were entered, how many of
them improved the point they were given, the size of that improvement, the
evaluations each search spent, the final cost and the wall time.

The local-search count is taken from the LS_AUDIT CSV, exactly as the round-1
smoke counted it: improvelocalsolver_ appends one row per entry/exit pair, with
f_in, f_out and improved, so the row count IS the number of local searches and
is independent of whatever each solver decides to print.

NOT every one of those rows is a local search that ran. Every solver wrapper
asks ls_budget_stop before an evaluation, so past maxtime - LS_T_SAFETY the eSS
keeps launching searches that hand the point straight back -- 44 % of task
2.13's cmaes rows, 29 % of task 2.8's -- and improvelocalsolver_ records each
one. The CSV now carries a `ran` column for exactly this (0 = the guard stopped
the search on its first question), and the table below reports:

  LS        all rows, the round-1 basis
  ran       rows with ran = 1, i.e. searches that took at least one step
  impr%     improved over LS      <- the basis the REFERENCE values below were
                                     measured on, so the regression rules use
                                     this one and not the next
  impr/ran  improved over ran     <- what the solver actually did

For a run whose binary predates the column, `ran` is recovered from the logs
where the solver prints enough to recover it (cmaes: "evals=1 gens=0"; fides:
"niter=1 local_evals=2 budget_exhausted=1") and reported as n/a otherwise. The
source is named under the table, so no number is silently of mixed provenance.

The evaluations per search come from the log file instead (printlsendlog:
"... - N evals"), because no CSV column carries them and only a few of the
solvers print a local_evals= line of their own (the fides and fidesc families
among them: "fides gn=..." and "fidesc gn=...", which the pattern "fides gn="
alone does not match). That log line is written only when <iterprint> is 1,
which the job forces.

Usage: python3 validation/collect_phase2_smoke.py [BASE_DIR]
"""
import csv
import glob
import os
import re
import statistics
import sys

# The run folder written by job_phase2_smoke.sh; no default, it is the
# first argument or $PHASE2_SMOKE_DIR.
RUN_DIR_ENV = "PHASE2_SMOKE_DIR"

# Order of the array tasks, so the table reads the same way every time.
ORDER = ["dhc", "nl2sol.dn2fb", "nl2sol.dn2gb", "nlopt.SBPLX", "nlopt.BOBYQA",
         "nlopt.PRAXIS", "nlopt.LBFGS", "nlopt.VAR1", "cmaes", "fides",
         "fides.gn", "fidesc", "fidesc.gn", "misqp_e100", "misqp_e1000",
           "ctrl_constraints_dhc"]

# Round-1 smoke reference on VEP P1 (jobs 9260368 / 9260550) plus the values
# recorded in the internal solver matrix (2026-08) for the solvers round 1 did not
# re-measure. Two regression rules, either one is enough:
#   - drop rule:  pct < ref - 20            (an absolute 20-point drop)
#   - floor rule: ref <= 25 and pct < 0.5 * ref   (a relative halving; the
#     drop rule alone is blind here, since for ref <= 20 "ref - 20" is <= 0
#     and no percentage can ever be below it)
# Zero local searches is always a regression regardless of either rule.
REFERENCE = {
    "dhc": 100.0,
    "nl2sol.dn2fb": 88.0,
    "nl2sol.dn2gb": 93.0,
    "nlopt.SBPLX": 100.0,
    "nlopt.BOBYQA": 100.0,
    "nlopt.PRAXIS": 100.0,
    "nlopt.LBFGS": 100.0,
    "nlopt.VAR1": 100.0,
    "cmaes": 19.0,
    "fides": 42.0,
    "fides.gn": 42.0,
}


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


def never_ran(d, rows):
    """(count, source) for the local searches that never took a step.

    From the `ran` column when the binary that wrote the CSV had one. For older
    runs, from the per-search log lines of the two solvers that print enough to
    recover it -- and None, meaning "not recoverable", for the rest, rather
    than a guess.
    """
    if rows and "ran" in rows[0]:
        return sum(1 for r in rows if r.get("ran") == "0"), "ran column"
    try:
        txt = open(os.path.join(d, "stdout.log"), errors="replace").read()
    except OSError:
        return None, "no stdout.log"
    # cmaes: the initial point is evaluated before the generation loop, so a
    # search the guard cut at generation 0 spent exactly one evaluation.
    hits = re.findall(r"CMA-ES done:.*?evals=1 gens=0", txt)
    if hits:
        return len(hits), "log: cmaes evals=1 gens=0"
    # fides: the guard answers inside the evaluation callback, so a cut search
    # gets one non-evaluable point and fides gives up after one iteration.
    # fidesc never needs this recovery -- every binary that has it writes the
    # ran column -- and its cut search has another shape (exit=-7 niter=0), so
    # this pattern stays fides-only; a fidesc log only says "none found".
    hits = re.findall(r"fides gn=\d+ exit=.*?niter=1 local_evals=2.*?"
                      r"budget_exhausted=1", txt)
    if hits:
        return len(hits), "log: fides niter=1 local_evals=2"
    if "CMA-ES done:" in txt or re.search(r"fidesc? gn=", txt):
        return 0, "log: none found"
    return None, "not recoverable from this solver's log"


def evals_per_search(d):
    """Evaluations spent by each local search, from the log files."""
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
    """Best cost reported by the run; falls back to the audit CSV."""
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


def grep(d, name, pattern):
    try:
        txt = open(os.path.join(d, name), errors="replace").read()
    except OSError:
        return []
    return re.findall(pattern, txt)


def fmt(v, spec="%.4g"):
    return "n/a" if v is None else spec % v


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else os.environ.get(RUN_DIR_ENV)
    if not base:
        sys.exit("usage: collect_phase2_smoke.py BASE_DIR (or set %s)" % RUN_DIR_ENV)
    labels = [s for s in ORDER if os.path.isdir(os.path.join(base, s))]
    labels += sorted(s for s in os.listdir(base)
                     if os.path.isdir(os.path.join(base, s)) and s not in ORDER)

    print("base: %s" % base)
    print("%-22s %3s %6s %6s %7s %9s %6s %9s %12s %10s %16s %6s" % (
        "label", "rc", "LS", "ran", "impr%", "impr/ran", "kept%", "med.impr",
        "evals/LS med", "evals max", "final cost", "wall"))
    print("-" * 140)

    regressions = []
    flagged = []
    noop_notes = []
    for s in labels:
        d = os.path.join(base, s)
        st = read_status(d)
        rows = read_rows(d)
        ls = len(rows)
        imp = [r for r in rows if r.get("improved") == "1"]
        pct = (100.0 * len(imp) / ls) if ls else 0.0
        rel = []
        for r in imp:
            try:
                rel.append(abs(float(r["rel_improv"])))
            except (KeyError, TypeError, ValueError):
                pass
        med_rel = statistics.median(rel) if rel else None
        # A search that gives the point back unchanged is NOT a solver that did
        # nothing wrong: on a run that has already converged it is the correct
        # answer, and it is the difference between "stalled at the optimum" and
        # "never dispatched". improved is a strict < on a cost the eSS
        # RE-evaluates after the solver returns, so a returned-unchanged point
        # can come back a couple of ULPs off; 1e-12 relative is the threshold.
        kept = 0
        for r in rows:
            if r.get("improved") == "1":
                continue
            try:
                if abs(float(r["rel_improv"])) <= 1e-12:
                    kept += 1
            except (KeyError, TypeError, ValueError):
                pass
        kept_pct = (100.0 * kept / ls) if ls else 0.0
        # The searches that never took a step, out of the denominator.
        noop, noop_src = never_ran(d, rows)
        if noop is None:
            ran = None
            pct_ran = None
        else:
            ran = ls - noop
            pct_ran = (100.0 * len(imp) / ran) if ran else None
        noop_notes.append((s, ls, noop, noop_src))
        ev = evals_per_search(d)
        med_ev = statistics.median(ev) if ev else None
        max_ev = max(ev) if ev else None
        cost = final_cost(d, rows)

        print("%-22s %3s %6d %6s %6.1f%% %8s %5.1f%% %9s %12s %10s %16.6g %6s" % (
            s, st.get("rc", "?"), ls,
            "n/a" if ran is None else "%d" % ran,
            pct,
            "n/a" if pct_ran is None else "%.1f%%" % pct_ran,
            kept_pct, fmt(med_rel, "%.3f"),
            fmt(med_ev, "%.0f"), fmt(max_ev, "%.0f"), cost,
            st.get("wall", "?")))

        # The REFERENCE values were measured over ALL audit rows (round 1 and
        # the internal solver matrix of 2026-08), so the rules below compare pct, not
        # pct_ran. Changing the basis would make the comparison meaningless in
        # both directions; impr/ran is reported next to it instead.
        ref = REFERENCE.get(s)
        if ref is not None:
            if ls == 0:
                regressions.append("%s: 0 local searches (reference %.0f%%)"
                                   % (s, ref))
            else:
                drop_rule = pct < ref - 20.0
                floor_rule = ref <= 25.0 and pct < 0.5 * ref
                explained = pct + kept_pct >= ref - 20.0
                if floor_rule:
                    # The floor rule fires as a finding regardless of kept%:
                    # a low baseline halved is not "explained" just because
                    # the rest of the searches gave the point back unchanged
                    # -- see cmaes, where kept% is high AND the final cost is
                    # orders of magnitude worse than every other solver.
                    regressions.append(
                        "%s: improved %.1f%% vs reference %.0f%% "
                        "[rule: floor, ref<=25%% and pct<ref/2 (%.1f%% < "
                        "%.1f%%)], kept%% %.1f%%" % (s, pct, ref, pct,
                                                     0.5 * ref, kept_pct))
                elif drop_rule and not explained:
                    regressions.append(
                        "%s: improved %.1f%% vs reference %.0f%% "
                        "[rule: drop, pct < ref-20, drop of %.1f points], "
                        "and only %.1f%% of the rest gave the point back "
                        "unchanged" % (s, pct, ref, ref - pct, kept_pct))
                elif drop_rule:
                    flagged.append(
                        "%s: improved %.1f%% vs reference %.0f%% "
                        "[rule: drop, pct < ref-20], but %.1f%% of the "
                        "searches returned the point unchanged (converged "
                        "run, not a dispatch failure)" % (s, pct, ref, kept_pct))
        elif ls == 0 and not s.startswith("ctrl"):
            regressions.append("%s: 0 local searches" % s)

    print()
    print("local searches that never took a step (the guard stopped them on its")
    print("first question; they are in LS and in impr%, not in impr/ran)")
    for s, ls, noop, src in noop_notes:
        if noop is None:
            print("  %-22s   n/a of %-6d  (%s)" % (s, ls, src))
        else:
            share = (100.0 * noop / ls) if ls else 0.0
            print("  %-22s %5d of %-6d  %5.1f%%  (%s)" % (s, noop, ls, share, src))

    print()
    # fides and fidesc: how often the budget guard, and not the solver, ended
    # the search, and the exact shape of the exit line the collectors parse.
    # "fides gn=" does not match "fidesc gn=" (the c sits before the blank), so
    # each family is read with its own prefix.
    for s in ("fides", "fides.gn", "fidesc", "fidesc.gn"):
        d = os.path.join(base, s)
        if not os.path.isdir(d):
            continue
        prefix = "fidesc" if s.startswith("fidesc") else "fides"
        lines = grep(d, "stdout.log", prefix + r" gn=\d+ exit=.*")
        be = [l for l in lines if "budget_exhausted=1" in l]
        raw = [l for l in lines if "raw=" in l]
        print("%s: exit lines=%d  budget_exhausted=%d  with raw=%d"
              % (s, len(lines), len(be), len(raw)))
        if lines:
            print("   sample: %s" % lines[0].strip())
        if be:
            print("   sample budget_exhausted: %s" % be[0].strip())

    # misqp: the number task 2.9 needs -- evaluations per search against the cap.
    for s in ("misqp_e100", "misqp_e1000"):
        d = os.path.join(base, s)
        if not os.path.isdir(d):
            continue
        cap = int(s.split("_e")[1])
        ev = evals_per_search(d)
        print("\n%s (evalmax=%d): %d searches" % (s, cap, len(ev)))
        if ev:
            over = [e for e in ev if e > cap]
            print("   evals per search: min=%d med=%.0f max=%d" %
                  (min(ev), statistics.median(ev), max(ev)))
            print("   over the cap: %d/%d searches, worst overshoot=%d"
                  % (len(over), len(ev), max(ev) - cap))
            print("   first 20: %s" % ev[:20])
        crash = grep(d, "stderr.log", r".*ql\.f.*")
        crash += grep(d, "stdout.log", r".*ql\.f.*")
        if crash:
            print("   MISQP library crash: %s" % crash[0].strip())

    # Round-6 control: is the reported point still feasible?
    d = os.path.join(base, "ctrl_constraints_dhc")
    if os.path.isdir(d):
        print()
        check_constraints(d)

    print()
    if regressions:
        print("REGRESSIONS (%d):" % len(regressions))
        for r in regressions:
            print("  - %s" % r)
    else:
        print("No regression: every solver entered local searches, and every "
              "improvement fraction that fell more than 20 points is "
              "accounted for by searches that returned the point unchanged.")
    if flagged:
        print("")
        print("BELOW REFERENCE BUT EXPLAINED (%d):" % len(flagged))
        for r in flagged:
            print("  - %s" % r)


def check_constraints(d):
    """The five constraints of benchmarks/customized/example.c on the answer.

    Same arithmetic as validation/job_constraints.sh, so the verdict is
    comparable with round 6 line for line.
    """
    try:
        txt = open(os.path.join(d, "stdout.log"), errors="replace").read()
    except OSError:
        print("ctrl_constraints_dhc: no stdout.log")
        return
    m = re.search(
        r"BEST SOLUTION:\s*((?:\s*-?\d+\.\d+\s*)+)f\(x\)=(-?\d+\.\d+)", txt)
    if not m:
        print("ctrl_constraints_dhc: no BEST SOLUTION block")
        return
    x = [float(v) for v in m.group(1).split()]
    f = float(m.group(2))
    k1 = 0.09755988
    k3 = 0.0391908
    k2 = 0.99 * k1
    k4 = 0.9 * k3
    g = [x[3] - x[2] + x[1] - x[0] + k4 * x[3] * x[5],
         x[0] - 1 + k1 * x[0] * x[4],
         x[1] - x[0] + k2 * x[1] * x[5],
         x[2] + x[0] - 1 + k3 * x[2] * x[4],
         x[4] ** 0.5 + x[5] ** 0.5]
    worst = max(max(abs(v) for v in g[:4]), max(0.0, g[4] - 4.0))
    print("ctrl_constraints_dhc: f=%.6f (declared optimum -0.388811), "
          "worst violation=%.3e -> %s"
          % (f, worst, "FEASIBLE" if worst <= 1e-5 else "INFEASIBLE"))


if __name__ == "__main__":
    main()
