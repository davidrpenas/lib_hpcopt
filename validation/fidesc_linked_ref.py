#!/usr/bin/env python3
"""fidesc_linked_ref.py JSON [--perturb-f EPS] -- block 1fl of run_all_tests.sh.

Reads validation/fidesc_linked_ref.json (fidesc's linked-check fixtures, copied by
tools/vendor_fidesc.sh) and writes on stdout the flat text that
validation/test_fidesc_linked.c reads on stdin:

    TOL <f_rel> <x_rel>
    PROBLEMS <count>
    P <name> <pid> <fun_kind 0|1|2> <hu_kind> <n> <m>
    LB ... / UB ... / X0 ... / F ... / X ...      (once per problem)

pid is the fidesprob id of fidesc's problems/fidesprob.h: 101 Rosenbrock,
102 Fletcher, 1..27 NIST (lib_hpcopt numbering). It is the problem's "pid" key
(fidesc's harness/linked_ref.py writes it); without one, the name "rosen" or
"fletcher", or a name starting "nistNN" (as in "nist01_misra1a_fg_bfgs"), gives it.

Every float is written with repr(), which reads back bit for bit (inf as "inf").
The schema is checked strictly: a missing key at the top level, in "tolerance"
or in a problem, a key that is neither required nor one of the record-only keys
fidesc's harness adds (pid, start, status, exitflag, iterations, nfev), a vector of the wrong
length, or a name with white space is a usage error (exit 2, nothing on stdout).
So a fixture that grew a field the C driver does not apply (an option, a start
id) cannot pass unnoticed.

--perturb-f EPS adds EPS * max(1, |f|) to every reference f: the block's negative
control. With EPS 1e-6 against an f_rel of 1e-8 every problem must FAIL.
"""
import argparse
import json
import re
import sys

KINDS = {"FG": 0, "FGH": 1, "RES": 2}
TOP = {"fidesc_commit", "generator", "tolerance", "problems"}
TOLKEYS = {"f_rel", "x_rel"}
PKEYS = {"name", "fun_kind", "hu_kind", "n", "m", "lb", "ub", "x0", "f", "x"}
PKEYS_RECORD = {"pid", "start", "status", "exitflag", "iterations", "nfev"}
NAMED_PIDS = {"rosen": 101, "fletcher": 102}


def pid_of(p):
    if "pid" in p:
        return int(p["pid"])
    if p["name"] in NAMED_PIDS:
        return NAMED_PIDS[p["name"]]
    m = re.match(r"nist(\d\d)(_|$)", p["name"])
    if m:
        return int(m.group(1))
    die("problem %r: no pid and no name that gives one" % (p["name"],))


def die(msg):
    print("FAIL: fidesc_linked_ref.py: " + msg, file=sys.stderr)
    sys.exit(2)


def vec(p, key, n):
    v = p[key]
    if not isinstance(v, list) or len(v) != n:
        die("problem %r: %s is not a list of n=%d numbers" % (p.get("name"), key, n))
    return " ".join(repr(float(t)) for t in v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("json")
    ap.add_argument("--perturb-f", type=float, default=0.0)
    a = ap.parse_args()
    with open(a.json) as fh:
        d = json.load(fh)
    if not isinstance(d, dict) or set(d) != TOP:
        die("top-level keys %s, expected %s" % (sorted(d) if isinstance(d, dict) else type(d), sorted(TOP)))
    tol = d["tolerance"]
    if not isinstance(tol, dict) or set(tol) != TOLKEYS:
        die("tolerance keys %s, expected %s" % (sorted(tol), sorted(TOLKEYS)))
    probs = d["problems"]
    if not isinstance(probs, list) or not probs:
        die("no problems")
    out = ["TOL %r %r" % (float(tol["f_rel"]), float(tol["x_rel"])), "PROBLEMS %d" % len(probs)]
    for p in probs:
        if not isinstance(p, dict) or not PKEYS <= set(p) <= PKEYS | PKEYS_RECORD:
            die("problem keys %s, expected %s plus any of %s" % (
                sorted(p) if isinstance(p, dict) else p, sorted(PKEYS), sorted(PKEYS_RECORD)))
        name = p["name"]
        if not isinstance(name, str) or not name or any(c.isspace() for c in name):
            die("problem name %r" % (name,))
        if p["fun_kind"] not in KINDS:
            die("problem %r: fun_kind %r is not FG, FGH or RES" % (name, p["fun_kind"]))
        n, m, hu = int(p["n"]), int(p["m"]), int(p["hu_kind"])
        if n < 1 or m < 0 or not 0 <= hu <= 12:
            die("problem %r: n=%d m=%d hu_kind=%d" % (name, n, m, hu))
        f = float(p["f"])
        f += a.perturb_f * max(1.0, abs(f))
        pid = pid_of(p)
        if not (pid in (101, 102) or 1 <= pid <= 27):
            die("problem %r: pid %d is not 101, 102 or 1..27" % (name, pid))
        out.append("P %s %d %d %d %d %d" % (name, pid, KINDS[p["fun_kind"]], hu, n, m))
        out.append("LB " + vec(p, "lb", n))
        out.append("UB " + vec(p, "ub", n))
        out.append("X0 " + vec(p, "x0", n))
        out.append("F %r" % f)
        out.append("X " + vec(p, "x", n))
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
