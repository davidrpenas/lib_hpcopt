#!/usr/bin/env python3
"""Block 1cc: a 3-rank COSHADE run on BBOB f15 dim 10, seeded, eval-bounded.
usage: test_coshade_run.py <run.log> <run dir>
What is asserted: the integration checks of a COSHADE run."""
import re, sys, os, json
log, rundir = sys.argv[1], sys.argv[2]
text = open(log, errors="replace").read()
fails = []
def ok(c, what):
    print(("ok  : " if c else "FAIL: ") + what)
    if not c: fails.append(what)
m = re.search(r"Collective init: t_eval=\s*\S+ s \(mean of \d+ over \d+ ranks, max\s*\S+ s\), est\. evals/worker=\d+ NP0=(\d+) rule=(\d)", text)
ok(m is not None, "collective-init line present")
if m:
    ok(int(m.group(1)) == 180 and m.group(2) == "1", "eval-bounded: NP0 = 18*10 by rule 1")
ok(len(re.findall(r"\[PROCESSOR ID=[12]\] Settings: profile=[123] balance=", text)) == 2, "one settings line per worker")
FREE = r"(dhc|nlopt\.SBPLX|nlopt\.BOBYQA|nlopt\.PRAXIS|cmaes)"
worker_lines = re.findall(r"\[PROCESSOR ID=[12]\] Settings: .*$", text, flags=re.M)
ok(len(worker_lines) == 2 and all(re.search(r"solvers=" + FREE + "/" + FREE, l) for l in worker_lines),
   "BBOB has no derivatives: both arms derivative-free on EVERY worker")
ok("Roulette: ran=" in text, "at least one local search through the roulette")
ok(re.search(r"LPSR: population reduced from \d+ to 4\b", text) is not None, "population reaches 4")
ok("COSHADE adapt: worker=" in text, "at least one adaptation decision on the master")
# Not just a decision: one the worker ADOPTED. An accept=0 (action 4, the cap is
# spent) changes nothing on the worker, so a run whose every decision is a
# refusal exercises the master's bookkeeping and nothing of coshade_adapt_slave.
ok(re.search(r"COSHADE adapt: worker=\d+ action=\d+ source=\d+ accept=1 config=\d+", text) is not None,
   "at least one ADOPTED adaptation (accept=1)")
ok(len(re.findall(r"\] Reception: lineage=\d+ worst=\d+ discard=\d+", text)) == 2, "reception counters per worker")
recv = [tuple(map(int, t)) for t in re.findall(r"Reception: lineage=(\d+) worst=(\d+) discard=(\d+)", text)]
ok(sum(a + b for a, b, _ in recv) >= 1, "at least one solution inserted by lineage or worst")
# The check asks for BOTH reception branches in the
# integration run, not just one of them: branch 1 replaces the candidate's own
# ancestor, branch 2 replaces the worst row and makes it inherit the id, and
# they are different code paths in coshade_lineage_receive.
ok(sum(a for a, _, _ in recv) >= 1, "at least one lineage replacement (branch 1)")
ok(sum(b for _, b, _ in recv) >= 1, "at least one worst-row inheritance (branch 2)")
h5 = os.path.join(rundir, "results.h5")
ok(os.path.exists(h5), "results.h5 written")
if os.path.exists(h5):
    try:
        import h5py
    except ImportError:
        h5py = None
    ok(h5py is not None, "h5py importable in the gate env (the structural checks need it)")
    if h5py is not None:
        with h5py.File(h5, "r") as f:
            ok("worker_1" in f and "worker_2" in f, "two worker groups")
            ok(f.attrs.get("num_workers", 0) >= 2, "num_workers >= 2")
            # Task 9: the telemetry the method records reaches the merged
            # file. Both workers, because both draw a configuration and both
            # end with reception counters; the master has settings but no
            # reception, which is why only the workers are asserted here.
            ok(all(("settings" in f["worker_%d" % w] and "reception" in f["worker_%d" % w])
                   for w in (1, 2)),
               "settings and reception groups per worker")
            ok(all(f["worker_%d/settings/rows" % w].shape[1] == 15 for w in (1, 2)),
               "15 settings columns")
js = os.path.join(rundir, "results.json")
ok(os.path.exists(js), "results.json written")
if os.path.exists(js):
    with open(js, errors="replace") as fh:
        doc = json.load(fh)
    by_idp = dict((w.get("idp"), w) for w in doc.get("workers", []))
    ok(all(by_idp.get(w, {}).get("settings", {}).get("rows") for w in (1, 2)),
       "workers[].settings.rows non-empty in the JSON for both workers")
if fails:
    print("test_coshade_run: FAILED", len(fails)); sys.exit(1)
print("test_coshade_run: PASSED (0 failures)")
