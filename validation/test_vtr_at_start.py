#!/usr/bin/env python3
"""validation/test_vtr_at_start.py -- block 1vt: a <vtr> the initial population already meets.

    test_vtr_at_start.py BINARY [BINARY ...]

ScatterSearch and shade stop at their first stopping check when the best value of the initial population is
<= <vtr> (check_stopping_criteria: fin = 3) and report the target reached, having done next to nothing -- right as
far as the code can tell, so nothing said the input was wrong. That is what a <vtr> of 0 does to a cost that can be
negative (PEtab_PL_v4_0_0: a Gaussian negative log-likelihood with estimated noise parameters) at its first negative
value, and several shipped templates carry <vtr> 0. Each sequential BINARY (an MPI build is skipped: these methods
are sequential) runs BBOB f1, d4, on both methods:

  * <vtr> 1e300, which the initial population always meets: rc 0, and one warning on stderr naming the initial
    best and the <vtr>, both read back as the numbers they are (and not the end-of-run one as well);
  * <vtr> -1e30, which nothing meets: rc 0 and no such warning.

And a <vtr> of 0 that a negative cost meets LATER, which the start cannot see (PEtab_PL_v4_0_0's initial
population is positive): BBOB f2, d4 (the separable ellipsoid, fopt -209.88), whose initial population costs
1e3-1e6 and whose first local search goes below 0, with a local search and <vtr> 0 -- rc 0, no start warning, and
one warning at the end that the run stopped on its target with a negative cost, naming f < 0 and the <vtr>.

The runs start in an empty working directory of their own with links to lib/ and benchmarks/, as block 1ls does.
"""
import os
import re
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import input_harness as H  # noqa: E402
import test_log_search_input as L  # noqa: E402

FAILS = []
CHECKS = [0]
WARN = "WARNING: the best value of the initial population already meets the target"
WARN_END = "WARNING: the run stopped on its target with a NEGATIVE cost"
LINE = re.compile(r"^\s*f = (\S+) <= <vtr> = (\S+)\s*$", re.M)


def ok(cond, what):
    CHECKS[0] += 1
    print("%-4s: %s" % ("ok" if cond else "FAIL", what))
    if not cond:
        FAILS.append(what)


def run(binary, tmp, method, vtr, fid=1, local_search="0", maxeval="400"):
    d = L.make_doc(method, "seq", log_search="0", local_search=local_search, maxeval=maxeval, fid=fid)
    d["stop"] = [("vtr", vtr) if k == "vtr" else (k, v) for k, v in d["stop"]]
    name = "%s_f%d_%s" % (method, fid, vtr.replace("-", "m").replace("+", ""))
    px, _pj = L.write_pair(tmp, name, d)
    return L.run_binary(binary, px, tmp, name)


def cases(binary, tmp):
    for method in ("ScatterSearch", "shade"):
        rc, _out, err, _rd = run(binary, tmp, method, "1e300")
        n = err.count(WARN)
        m = LINE.search(err)
        f = float(m.group(1)) if m else None
        v = float(m.group(2)) if m else None
        ok(rc == 0 and n == 1, "%s, <vtr> 1e300: rc %d, the warning that the initial best meets the target "
           "printed %d time(s) (want 1)%s" % (method, rc, n, "" if n else " -- stderr: %r" % err[-300:]))
        ok(m is not None and v == 1e300 and f is not None and f <= v,
           "%s, <vtr> 1e300: the warning names the initial best and the <vtr> (f = %r, vtr = %r)" % (method, f, v))
        ok(WARN_END not in err, "%s, <vtr> 1e300: and not the end-of-run warning as well" % method)
        rc, _out, err, _rd = run(binary, tmp, method, "-1e30")
        ok(rc == 0 and WARN not in err and WARN_END not in err,
           "%s, <vtr> -1e30: rc %d and no such warning" % (method, rc))
        # a <vtr> of 0 met later, by a negative cost the start did not have
        rc, _out, err, _rd = run(binary, tmp, method, "0", fid=2, local_search="1", maxeval="20000")
        n = err.count(WARN_END)
        m = LINE.search(err)
        f = float(m.group(1)) if m else None
        v = float(m.group(2)) if m else None
        ok(rc == 0 and WARN not in err and n == 1,
           "%s, BBOB f2 with <vtr> 0: rc %d, no start warning, and the warning that the run stopped on its target "
           "with a negative cost printed %d time(s) (want 1)%s"
           % (method, rc, n, "" if n else " -- stderr: %r" % err[-300:]))
        ok(m is not None and v == 0.0 and f is not None and f < 0.0,
           "%s, BBOB f2 with <vtr> 0: the warning names the negative best and the <vtr> (f = %r, vtr = %r)"
           % (method, f, v))


def main(argv):
    bins = [os.path.abspath(b) for b in argv[1:]]
    if not bins:
        print("usage: test_vtr_at_start.py BINARY [BINARY ...]")
        return 2
    os.chdir(ROOT)
    ran = 0
    for b in bins:
        build = H.detect_build(b, os.path.join(ROOT, H.PROBE_INPUT))
        print("--- %s (%s build)" % (b, build))
        if build != "seq":
            print("SKIP: ScatterSearch and shade run on the sequential build only")
            continue
        ran += 1
        with tempfile.TemporaryDirectory(prefix="t1vt_") as tmp:
            cases(b, tmp)
    if not ran:
        print("SKIP: no sequential binary among %s" % " ".join(bins))
        return 0
    print("\n%s: %d checks, %d failed" % ("PASSED" if not FAILS else "FAILED", CHECKS[0], len(FAILS)))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
