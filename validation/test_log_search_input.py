#!/usr/bin/env python3
"""validation/test_log_search_input.py -- block 1ls: <log_search> from the input to the run.

    test_log_search_input.py [--only parse|refuse|run] BINARY [BINARY ...]

Each BINARY is asked which build it is (input_harness.detect_build) and gets the cases its build can run:

  parse   (both builds, --dump-config) the XML and the JSON twin of the same input dump the same lines and
          `run.log_search=1`; an absent field dumps `run.log_search=0`; the JSON `true` is 1; any value but 0
          or 1 is ERROR[44] naming <log_search>, on both routes.
  refuse  (a real run that ends at setup, before a single evaluation) ERROR[66] for a method other than
          ScatterSearch/shade (MPI build: saCeSS, coshade), for <log_scale> 0 and for integer variables
          (sequential build), each with its cause on stderr, the same on both routes. ERROR[67] cannot be
          reached from an input since 2026-10-22: the log variant runs every local solver of the input's list
          (log_search_solvers == hpcopt_local_solvers), so each of the fourteen passes the setup in <solver>
          (fides.gn and fidesc.gn on VEP P1: BBOB has no residuals), and a <finish> and a <local_solvers> pair
          do, on both
          routes; and a name off that list is ERROR[13] in the parser first (block 1na's test_log_search.c
          holds the refusal itself, with such a name).
          <local_search> 0 is not refused whatever the solver says.
  run     (sequential build, BBOB, a few hundred evaluations, HPCOPT_CHECK_BOX=1) ScatterSearch + dhc,
          ScatterSearch + fides, ScatterSearch + misqp, shade on a roulette, and ScatterSearch + cmaes,
          nlopt.SBPLX, nlopt.BOBYQA and nlopt.PRAXIS (whose local search must be seen to run) finish rc 0 with
          no ERROR[60], print the stdout line of the log variant, record `log_search` 1 in results.json, and
          write a /global/x inside [lb, ub]; the normal-variant twin prints no such line and records 0. The two
          gradient NLopt solvers need a gradient, which BBOB does not have: ScatterSearch + nlopt.LBFGS and
          + nlopt.VAR1 run the log variant on VEP P1 (analytic gradient, a box [-5, 0] that its shifted log
          image [0, 1.79] misses), with the same checks and the NLopt search on stdout. The box is [10, 1000],
          disjoint from its own log image [2.30, 6.91]: a
          log coordinate that left the method without E would lie outside it (on [-5, 5] the image of the
          shifted log box, [0, 2.40], is inside it, and such a defect would pass). And /global/fx is a cost the
          binary gives /global/x: a natural-variant run with that x as its one <point> evaluates it, and one
          of the costs it counted (HPCOPT_ANYTIME_ALL=1) is /global/fx, bit for bit.

The runs start in an empty working directory of their own with links to lib/ and benchmarks/, as block 1om's
do (lib/misqp is on a relative rpath). Exit 0 when every case of every binary passes.
"""
import json
import math
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import input_harness as H  # noqa: E402

FAILS = []
CHECKS = [0]

# VEP P1 reads its connectome from here. Without it the Python module fails to import and the binary,
# which does not refuse that, evaluates every point to 0: the VEP cases would pass on nothing. The
# rule of run_all_tests.sh's skip_component: a SKIP line and a log entry, or a FAIL when
# HPCOPT_SUITE_REQUIRE_ALL=1.
VEP_DATA = os.path.join(ROOT, "benchmarks", "python", "ExperimentalData")


def ok(cond, what):
    CHECKS[0] += 1
    print("%-4s: %s" % ("ok" if cond else "FAIL", what))
    if not cond:
        FAILS.append(what)


def have_vep_data(what):
    """True when the VEP data is in the tree. Otherwise the VEP cases of `what` are skipped, said and
    logged, or failed under HPCOPT_SUITE_REQUIRE_ALL=1; False either way."""
    if os.path.isdir(VEP_DATA):
        return True
    if os.environ.get("HPCOPT_SUITE_REQUIRE_ALL") == "1":
        ok(False, "%s: VEP data not in this tree (%s is missing), and HPCOPT_SUITE_REQUIRE_ALL=1"
           % (what, VEP_DATA))
        return False
    print("SKIP: VEP data not in this tree (%s)" % what)
    if os.environ.get("HPCOPT_SUITE_SKIPS"):
        with open(os.environ["HPCOPT_SUITE_SKIPS"], "a") as fh:
            fh.write("part VEP data\n")
    return False


# ---------------------------------------------------------------------------
# the inputs: one document, written as XML and as JSON
# ---------------------------------------------------------------------------

def make_doc(method, build, log_search="1", log_scale="1", local_search="1", solver="dhc", finish=None,
             local_solvers=None, int_var="0", dim=4, fid=1, maxeval="300", outputs=True, lb="-5", ub="5",
             point=None):
    """An ordered description of an input: [(section, [(key, value)])]. log_search None = absent."""
    run = [("typebench", "noiselessBBOB"), ("id", str(fid)), ("log_scale", log_scale)]
    if log_search is not None:
        run.append(("log_search", log_search))
    run += [("detail_output", "0"), ("hdf5_output", "0"), ("json_output", "1" if outputs else "0"),
            ("verbose", "1"), ("seed", "20261020"), ("local_search", local_search)]
    stop = [("maxevaluation", maxeval), ("maxtime", "60"), ("vtr", "-1e30")]
    lo = [("solver", solver)]
    if finish is not None:
        lo.append(("finish", finish))
    if local_solvers is not None:
        lo.append(("local_solvers", local_solvers))
    lo += [("tol", "2"), ("evalmax", "200"), ("iterprint", "0"), ("n1", "1"), ("n2", "5"),
           ("balance", "0.25")]
    prob = [("dim", str(dim)), ("ineq", "0"), ("neq", "0"), ("int_var", int_var), ("bin_var", "0"),
            ("lb", ",".join([lb] * dim)), ("ub", ",".join([ub] * dim))]
    if point is not None:
        prob.append(("point", ",".join("%.17g" % v for v in point)))
    doc = {"run": run, "stop": stop, "method": method, "local": lo, "problem": prob,
           "par": build == "mpi"}
    return doc


def to_xml(d):
    out = ["<xml>", "  <run>"]
    out += ["    <%s> %s </%s>" % (k, v, k) for k, v in d["run"]]
    out.append("    <stopping_criteria>")
    out += ["      <%s> %s </%s>" % (k, v, k) for k, v in d["stop"]]
    out += ["    </stopping_criteria>", "  </run>", '  <method name="%s">' % d["method"], "    <local_options>"]
    out += ["      <%s> %s </%s>" % (k, v, k) for k, v in d["local"]]
    out += ["    </local_options>", "  </method>"]
    if d["par"]:
        out += ['  <parallelization name="cooperative">', "    <reception_threshold> 1 </reception_threshold>",
                "  </parallelization>"]
    out.append("  <problem>")
    out += ["    <%s> %s </%s>" % (k, v, k) for k, v in d["problem"]]
    out += ["  </problem>", "</xml>", ""]
    return "\n".join(out)


def _num(v):
    """the JSON value for one text: a number when the text is one (the generator's rule), else the text"""
    try:
        f = float(v)
    except ValueError:
        return v
    return int(f) if f == int(f) and "." not in v and "e" not in v.lower() else f


def to_json(d, overrides=None):
    run = dict((k, _num(v)) for k, v in d["run"])
    run["stopping_criteria"] = dict((k, _num(v)) for k, v in d["stop"])
    for k, v in (overrides or {}).items():
        run[k] = v
    lo = dict((k, v if k in ("solver", "finish", "local_solvers") else _num(v)) for k, v in d["local"])
    doc = {"run": run, "method": {"@name": d["method"], "local_options": lo}}
    if d["par"]:
        doc["parallelization"] = {"@name": "cooperative", "reception_threshold": 1}
    doc["problem"] = dict((k, v if k in ("lb", "ub") else _num(v)) for k, v in d["problem"])
    return json.dumps(doc, indent=2) + "\n"


VEP_DIM = 85
VEP_LB = [-5.0] * 84 + [0.0]
VEP_UB = [0.0] * 84 + [2.0]


def make_vep_doc(solver, log_search="1", local_search="1", maxeval="400", point=None):
    """VEP P1 (benchmarks/python/P1.py, the user's model: never edited), ScatterSearch: the problem with an
    analytic gradient that is cheapest to run, for the two gradient NLopt solvers. Its box is P1's."""
    d = make_doc("ScatterSearch", "seq", log_search=log_search, local_search=local_search, solver=solver,
                 maxeval=maxeval, dim=VEP_DIM, point=point)
    d["run"] = [("typebench", "pythonNLP") if k == "typebench" else (k, v) for k, v in d["run"]]
    d["local"] = [("evalmax", "100") if k == "evalmax" else (k, v) for k, v in d["local"]]
    d["problem"] = [("lb", ",".join("%g" % v for v in VEP_LB)) if k == "lb" else
                    ("ub", ",".join("%g" % v for v in VEP_UB)) if k == "ub" else (k, v) for k, v in d["problem"]]
    return d


def write_pair(tmp, name, d, json_overrides=None):
    px, pj = os.path.join(tmp, name + ".xml"), os.path.join(tmp, name + ".json")
    with open(px, "w") as f:
        f.write(to_xml(d))
    with open(pj, "w") as f:
        f.write(to_json(d, json_overrides))
    return px, pj


def dump_lines(raw):
    return [l for l in H.text(raw).splitlines() if "=" in l]


# ---------------------------------------------------------------------------
# parse
# ---------------------------------------------------------------------------

def parse_cases(binary, build, tmp):
    method = "saCeSS" if build == "mpi" else "ScatterSearch"
    tag = "[%s] " % build
    px, pj = write_pair(tmp, "p_on", make_doc(method, build, log_search="1"))
    rx, ox, ex = H.dump(binary, px)
    rj, oj, ej = H.dump(binary, pj)
    ok(rx == 0 and rj == 0, tag + "<log_search> 1: both routes dump (rc %d / %d)" % (rx, rj))
    ok("run.log_search=1" in dump_lines(ox), tag + "the XML dump says run.log_search=1")
    ok(ox == oj, tag + "the XML and the JSON twin dump the same lines")
    ok(H.stderr_signature(ex) == H.stderr_signature(ej) and b"unknown" not in ej,
       tag + "same stderr on both routes, no unknown-key warning")

    px, pj = write_pair(tmp, "p_absent", make_doc(method, build, log_search=None))
    rx, ox, _ = H.dump(binary, px)
    rj, oj, _ = H.dump(binary, pj)
    ok(rx == 0 and rj == 0 and "run.log_search=0" in dump_lines(ox) and ox == oj,
       tag + "absent: run.log_search=0 on both routes")

    px, pj = write_pair(tmp, "p_true", make_doc(method, build, log_search="1"), {"log_search": True})
    rj, oj, _ = H.dump(binary, pj)
    ok(rj == 0 and "run.log_search=1" in dump_lines(oj), tag + "JSON true is 1")

    for bad in ("2", "-1"):
        px, pj = write_pair(tmp, "p_bad", make_doc(method, build, log_search=bad))
        rx, ox, ex = H.dump(binary, px)
        rj, oj, ej = H.dump(binary, pj)
        said = (H.text(ox) + H.text(ex)).count("<log_search>") > 0 and (H.text(oj) + H.text(ej)).count("<log_search>") > 0
        ok(rx == 44 and rj == 44 and said, tag + "<log_search> %s: ERROR[44] naming <log_search> on both routes "
           "(rc %d / %d)" % (bad, rx, rj))


# ---------------------------------------------------------------------------
# refuse / run: a real run, in a working directory of its own
# ---------------------------------------------------------------------------

def run_binary(binary, inp, tmp, name, env_extra=None, timeout=300):
    wd = os.path.join(tmp, "wd_" + name)
    os.makedirs(wd)
    for link in ("lib", "benchmarks"):
        os.symlink(os.path.join(ROOT, link), os.path.join(wd, link))
    env = dict(os.environ)
    env.update(env_extra or {})
    try:
        p = subprocess.run([binary, inp, os.path.join(wd, "run")], cwd=wd, env=env, stdin=subprocess.DEVNULL,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=timeout)
        return p.returncode, H.text(p.stdout), H.text(p.stderr), os.path.join(wd, "run")
    except subprocess.TimeoutExpired:
        return 124, "", "timeout", os.path.join(wd, "run")


def error_lines(err):
    """the ERROR[nn] headline and the detail lines after it ('*\\t...'), without the MPI runtime's noise"""
    return [l for l in err.splitlines() if l.startswith("*\t")]


def refusal(binary, tmp, name, d, code, needle):
    px, pj = write_pair(tmp, name, d)
    rx, _ox, ex, _ = run_binary(binary, px, tmp, name + "_x")
    rj, _oj, ej, _ = run_binary(binary, pj, tmp, name + "_j")
    lx = error_lines(ex)
    head = "*\tERROR[%d]:" % code
    ok(rx == code and rj == code, "%s: exit %d on both routes (%d / %d)" % (name, code, rx, rj))
    ok(any(l.startswith(head) for l in lx) and any(needle in l for l in lx),
       "%s: stderr has %s and names the cause (%r)%s" % (name, head.strip(), needle,
                                                         "" if lx else " -- stderr: %r" % ex[-300:]))
    ok(lx == error_lines(ej), "%s: the same ERROR lines on both routes" % name)


# hpcopt_local_solvers (include/input/input_fields.h) without its empty name: every local solver an input may
# name, and since 2026-10-22 every one of them is on the log variant's list (block 1na pins both lists)
LOCAL_SOLVERS = ("nl2sol.dn2gb", "nl2sol.dn2fb", "dhc", "misqp", "nlopt.SBPLX", "nlopt.BOBYQA", "nlopt.PRAXIS",
                 "nlopt.LBFGS", "nlopt.VAR1", "cmaes", "fides", "fides.gn", "fidesc", "fidesc.gn")


def accepted(binary, tmp, name, d):
    """the setup takes the configuration on both routes: rc 0 and no ERROR line (the run is a short one)"""
    px, pj = write_pair(tmp, name, d)
    rx, _ox, ex, _ = run_binary(binary, px, tmp, name + "_x")
    rj, _oj, ej, _ = run_binary(binary, pj, tmp, name + "_j")
    ok(rx == 0 and rj == 0 and not error_lines(ex) and not error_lines(ej),
       "%s: accepted on both routes (rc %d / %d)%s" % (name, rx, rj,
                                                         "" if rx == 0 and rj == 0 else
                                                         " -- stderr: %r" % (ex or ej)[-300:]))


def refuse_cases(binary, build, tmp):
    if build == "mpi":
        refusal(binary, tmp, "r_sacess", make_doc("saCeSS", build), 66, "saCeSS")
        refusal(binary, tmp, "r_coshade", make_doc("coshade", build, solver="", local_solvers="dhc, nl2sol.dn2fb"),
                66, "coshade")
        return
    refusal(binary, tmp, "r_logscale0", make_doc("ScatterSearch", build, log_scale="0"), 66, "<log_scale>")
    refusal(binary, tmp, "r_intvar", make_doc("ScatterSearch", build, int_var="1"), 66, "integer")
    # Every local solver of the input's list is one the log variant runs: each passes the setup in <solver>,
    # and a <finish> and a <local_solvers> pair pass it too, on both routes (rc 0, no ERROR line). A name off
    # the list never reaches the log variant's check: the parser refuses it first, ERROR[13].
    # fides.gn and fidesc.gn need residuals, which BBOB does not have (ERROR[47], a setup refusal of their own,
    # not the log variant's): they are held on VEP P1, the cheapest problem with residuals
    for s in LOCAL_SOLVERS:
        if s in ("fides.gn", "fidesc.gn") and not have_vep_data("a_" + s.replace(".", "_")):
            continue
        d = make_vep_doc(s, maxeval="100") if s in ("fides.gn", "fidesc.gn") else make_doc("ScatterSearch", build,
                                                                                           solver=s, maxeval="100")
        accepted(binary, tmp, "a_" + s.replace(".", "_"), d)
    accepted(binary, tmp, "a_finish", make_doc("ScatterSearch", build, solver="dhc", finish="cmaes", maxeval="100"))
    accepted(binary, tmp, "a_pair", make_doc("shade", build, solver="", local_solvers="nlopt.SBPLX, fides",
                                             maxeval="100"))
    refusal(binary, tmp, "r_unknown", make_doc("ScatterSearch", build, solver="ipopt"), 13, "Unknown local solver")
    refusal(binary, tmp, "r_unknown_pair", make_doc("shade", build, solver="", local_solvers="dhc, ipopt"), 13,
            "Unknown local solver")
    # no local search: no local solver runs, whatever the slots name
    px, _pj = write_pair(tmp, "r_nols", make_doc("ScatterSearch", build, local_search="0", solver="misqp",
                                                 maxeval="200"))
    rc, out, err, _ = run_binary(binary, px, tmp, "r_nols")
    ok(rc == 0 and "ERROR[67]" not in err, "<local_search> 0 with <solver> misqp: not refused (rc %d)" % rc)


def results_json(rundir):
    p = os.path.join(rundir, "results.json")
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def costs_at(binary, tmp, name, x, lb, ub, vep=False):
    """The costs a natural-variant run of `binary` counts when x is its one <point>: ScatterSearch with no
    local search evaluates its first population, the point among them, and HPCOPT_ANYTIME_ALL=1 writes every
    counted evaluation. None when the run or the file is missing. vep: the point is VEP P1's."""
    if vep:
        d = make_vep_doc("dhc", log_search="0", local_search="0", maxeval="1", point=x)
    else:
        d = make_doc("ScatterSearch", "seq", log_search="0", local_search="0", maxeval="1", lb=lb, ub=ub, point=x)
    px, _pj = write_pair(tmp, name, d)
    rc, _out, _err, rundir = run_binary(binary, px, tmp, name,
                                        {"HPCOPT_ANYTIME_ALL": "1", "OMP_NUM_THREADS": "1"})
    p = os.path.join(rundir, "anytime_all_id0.csv")
    if rc != 0 or not os.path.exists(p):
        return None
    with open(p) as f:
        return [float(line.split(",")[2]) for line in f.read().splitlines()[1:] if line]


def in_box(x, lo, hi):
    return isinstance(x, list) and len(x) == 4 and all(lo <= v <= hi for v in x)


def run_cases(binary, build, tmp):
    if build != "seq":
        return
    # A box disjoint from its own log image: [log 10, log 1000] = [2.30, 6.91] lies outside [10, 1000], so
    # a coordinate of the method's space written as x is out of the box. On [-5, 5] it would not be: the
    # shifted log box, [log 1, log 11] = [0, 2.40], is inside [-5, 5].
    lb, ub = "10", "1000"
    box = (10.0, 1000.0)
    env = {"HPCOPT_CHECK_BOX": "1", "OMP_NUM_THREADS": "1"}
    # The derivative-free NLopt searches and cmaes run in the log variant too; each run must show that its
    # local search ran (the solver's own line), on 1500 evaluations so that ScatterSearch gets that far.
    runs = [("a_ess_dhc", make_doc("ScatterSearch", build, solver="dhc", maxeval="400", lb=lb, ub=ub), None),
            # fides' callback takes the method's point through E like the others: without it the objective
            # would get a coordinate of the log box, outside [10, 1000], and HPCOPT_CHECK_BOX ends the run
            # (BBOB gives no gradient, so each search ends at its start point; what is held is the map)
            ("a_ess_fides", make_doc("ScatterSearch", build, solver="fides", maxeval="400", lb=lb, ub=ub), None),
            ("a_ess_misqp", make_doc("ScatterSearch", build, solver="misqp", maxeval="400", lb=lb, ub=ub), None),
            ("a_shade_roulette", make_doc("shade", build, solver="", local_solvers="dhc, nl2sol.dn2fb",
                                          maxeval="400", lb=lb, ub=ub), None)]
    for s, line in (("cmaes", r"^CMA-ES done: "), ("nlopt.SBPLX", r"^NLopt alg=0 "), ("nlopt.BOBYQA", r"^NLopt alg=1 "),
                    ("nlopt.PRAXIS", r"^NLopt alg=2 ")):
        runs.append(("a_ess_" + s.replace(".", "_"),
                     make_doc("ScatterSearch", build, solver=s, maxeval="1500", lb=lb, ub=ub), line))
    for name, d, line in runs:
        px, _pj = write_pair(tmp, name, d)
        rc, out, err, rundir = run_binary(binary, px, tmp, name, env)
        ok(rc == 0 and "ERROR[60]" not in err, "%s: rc 0 and no ERROR[60] (rc %d%s)"
           % (name, rc, "" if rc == 0 else ", stderr " + repr(err[-300:])))
        if line is not None:
            ok(re.search(line, out, re.M) is not None, "%s: the local solver ran in the log variant (%s on stdout)"
               % (name, line))
        ok(re.search(r"^\* LOG SEARCH ENABLED: <log_search> 1", out, re.M) is not None,
           "%s: stdout says the log variant ran" % name)
        r = results_json(rundir)
        ok(r is not None and r.get("run", {}).get("log_search") == 1, "%s: results.json run.log_search = 1" % name)
        x = (r or {}).get("global", {}).get("x")
        fx = (r or {}).get("global", {}).get("fx")
        ok(in_box(x, *box), "%s: /global/x is natural, inside [lb, ub] = [10, 1000] (%r)" % (name, x))
        # E at the output, held both ways: the log image of the answer (what the writers would get without
        # E) is outside the box, so the check above has teeth; and the answer's cost is the cost of its x.
        if in_box(x, *box):
            y = [math.log(v) for v in x]
            ok(not in_box(y, *box), "%s: without E at the output /global/x would be its log image %r, "
               "outside [10, 1000]: the box check would fail" % (name, ["%.3f" % v for v in y]))
            costs = costs_at(binary, tmp, name + "_reeval", x, lb, ub)
            ok(costs is not None and isinstance(fx, float) and fx in costs,
               "%s: /global/fx %r is the cost the binary gives /global/x (a run with it as its <point>: %s)"
               % (name, fx, "no costs" if costs is None else "%d costs, best %r" % (len(costs), min(costs))))
    # The two gradient NLopt solvers on VEP P1, log variant. eSS stops on <maxevaluation> after its first
    # iteration and the final refinement runs the solver from the incumbent (the "NLopt alg=" line). Without E
    # at the output a coordinate of the first 84 would be its image log(x + 6) in [0, 1.79], outside [-5, 0].
    vep_solvers = (("nlopt.LBFGS", 3), ("nlopt.VAR1", 4)) if have_vep_data("a_ess_lbfgs_vep, a_ess_var1_vep") \
        else ()
    for solver, algo in vep_solvers:
        name = "a_ess_%s_vep" % solver.split(".")[1].lower()
        px, _pj = write_pair(tmp, name, make_vep_doc(solver))
        rc, out, err, rundir = run_binary(binary, px, tmp, name, env)
        ok(rc == 0 and "ERROR[60]" not in err and "ERROR[67]" not in err,
           "%s: rc 0, no ERROR[60] or ERROR[67] (rc %d%s)"
           % (name, rc, "" if rc == 0 else ", stderr " + repr(err[-300:])))
        ok(re.search(r"^\* LOG SEARCH ENABLED: <log_search> 1", out, re.M) is not None,
           "%s: stdout says the log variant ran" % name)
        ok(re.search(r"^NLopt alg=%d result=" % algo, out, re.M) is not None,
           "%s: %s ran (an 'NLopt alg=%d' line on stdout)" % (name, solver, algo))
        r = results_json(rundir)
        ok(r is not None and r.get("run", {}).get("log_search") == 1, "%s: results.json run.log_search = 1" % name)
        x = (r or {}).get("global", {}).get("x")
        fx = (r or {}).get("global", {}).get("fx")
        inside = isinstance(x, list) and len(x) == VEP_DIM and \
            all(lo <= v <= hi for v, lo, hi in zip(x, VEP_LB, VEP_UB))
        ok(inside, "%s: /global/x is natural, inside the box of P1" % name)
        if inside:
            y = [math.log(v + 6.0) for v in x[:84]]
            ok(any(v > 0.0 for v in y), "%s: without E at the output /global/x would hold log(x + 6) > 0, outside "
               "[-5, 0]: the box check would fail" % name)
            costs = costs_at(binary, tmp, name + "_reeval", x, None, None, vep=True)
            ok(costs is not None and isinstance(fx, float) and fx in costs,
               "%s: /global/fx %r is the cost the binary gives /global/x (a run with it as its <point>: %s)"
               % (name, fx, "no costs" if costs is None else "%d costs" % len(costs)))
    px, _pj = write_pair(tmp, "a_ess_normal", make_doc("ScatterSearch", build, log_search="0", maxeval="400",
                                                       lb=lb, ub=ub))
    rc, out, err, rundir = run_binary(binary, px, tmp, "a_ess_normal", env)
    r = results_json(rundir)
    ok(rc == 0 and "LOG SEARCH" not in out and r is not None and r.get("run", {}).get("log_search") == 0,
       "a_ess_normal: <log_search> 0 runs, prints no log-search line, records log_search 0")


def main(argv):
    only = None
    if len(argv) > 1 and argv[1] == "--only":
        only, argv = argv[2], argv[:1] + argv[3:]
    bins = [os.path.abspath(b) for b in argv[1:]]
    if not bins:
        print("usage: test_log_search_input.py [--only parse|refuse|run] BINARY [BINARY ...]")
        return 2
    # --dump-config from the repository root: lib/misqp/gnu/libmisqp.so is on a relative rpath and the binary
    # does not even start elsewhere (exit 127).
    os.chdir(ROOT)
    for b in bins:
        build = H.detect_build(b, os.path.join(ROOT, H.PROBE_INPUT))
        print("--- %s (%s build)" % (b, build))
        with tempfile.TemporaryDirectory(prefix="t1ls_") as tmp:
            if only in (None, "parse"):
                parse_cases(b, build, tmp)
            if only in (None, "refuse"):
                refuse_cases(b, build, tmp)
            if only in (None, "run"):
                run_cases(b, build, tmp)
    print("\n%s: %d checks, %d failed" % ("PASSED" if not FAILS else "FAILED", CHECKS[0], len(FAILS)))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
