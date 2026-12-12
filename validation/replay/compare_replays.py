#!/usr/bin/env python3
"""The b2 and head replays of the same traces, compared after the allowlist.

    compare_replays.py <b2 replay base> <head replay base>

Each base holds <fixture>/out (the files) and, next to out, out.stdout.rank<N>
and out.notes.rank<N>. For every fixture: every file output.c writes and every
per-rank stdout, with the replay root spelled <ROOT>, are rewritten by the
allowlist rules of their side and must then be byte-identical; every b2 note
must be one NOTES_OK lists and every head note must be absent. The report counts
how often each rule fired, so the documented differences are measured, not
assumed. Exit 1 on any unexplained difference.
"""
import collections
import fnmatch
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from allowlist_b2 import EXIT_OK, NOTES_OK, RULES  # noqa: E402
from check_fidelity import ours  # noqa: E402

FIRED = collections.Counter()


def files_of(root):
    out = {}
    if os.path.isdir(root):
        for n in ours(os.listdir(root)):
            out[n] = os.path.join(root, n)
    if os.path.exists(root + ".m"):
        out["<ROOT>.m"] = root + ".m"
    for f in glob.glob(root + ".stdout.rank*"):
        out["stdout" + f[len(root) + len(".stdout"):]] = f
    return out


def apply_rules(lines, side, rel, fixture):
    for r in RULES:
        if r.side not in (side, "both") or not fnmatch.fnmatch(rel, r.files):
            continue
        if r.fixtures is not None and fixture not in r.fixtures:
            continue
        if r.action == "skip_file":
            continue                 # a whole file: see skipped()
        rx = re.compile(r.pattern)
        if r.action == "drop_from":
            for i, l in enumerate(lines):
                if rx.search(l):
                    FIRED[r.id] += 1
                    # repl "blank_before": the printf that wrote the matched line
                    # opened with a newline, so the empty line before it is its own
                    cut = i - 1 if (r.repl == "blank_before" and i > 0 and lines[i - 1] == "") else i
                    # keep the final "" of a text that ended with a newline
                    lines = lines[:cut] + ([""] if lines[-1] == "" else [])
                    break
            continue
        out = []
        skip_blank = False
        skip_next = None
        for l in lines:
            if skip_blank and l == "":
                skip_blank = False
                FIRED[r.id] += 1
                continue
            skip_blank = False
            if skip_next is not None and l == skip_next:
                skip_next = None
                continue
            skip_next = None
            if r.action == "drop" and rx.search(l):
                FIRED[r.id] += 1
                continue
            if r.action == "drop_next" and rx.search(l):
                FIRED[r.id] += 1
                skip_next = r.repl
                continue
            if r.action == "sub":
                nl = rx.sub(r.repl, l)
                if nl != l:
                    FIRED[r.id] += 1
                l = nl
            if r.action == "drop_blank_after" and rx.search(l):
                skip_blank = True
            out.append(l)
        lines = out
    return lines


def skipped(rel, fixture):
    """A file a skip_file rule leaves out of this fixture's comparison."""
    for r in RULES:
        if (r.action == "skip_file" and fnmatch.fnmatch(rel, r.files)
                and (r.fixtures is None or fixture in r.fixtures)):
            FIRED[r.id] += 1
            return True
    return False


def rc_of(base, fixture):
    """The exit code the runner wrote next to a replay, or None."""
    p = os.path.join(base, fixture, "rc")
    if not os.path.exists(p):
        return None
    return int(open(p).read().strip() or "0")


def read(path, root):
    return open(path, encoding="latin-1").read().replace(root, "<ROOT>").split("\n")


def notes(root):
    res = []
    for f in sorted(glob.glob(root + ".notes.rank*")):
        for l in open(f):
            parts = l.split()
            if parts:
                res.append((parts[0], parts[1] if len(parts) > 1 else ""))
    return res


def compare(fixture, b2root, hdroot):
    probs = []
    fb, fh = files_of(b2root), files_of(hdroot)
    for rel in sorted(set(fb) | set(fh)):
        if skipped(rel, fixture):
            continue
        if rel not in fb or rel not in fh:
            probs.append("%s: %s exists on the %s side only" % (fixture, rel, "head" if rel in fh else "b2"))
            continue
        a = apply_rules(read(fb[rel], b2root), "b2", rel, fixture)
        b = apply_rules(read(fh[rel], hdroot), "head", rel, fixture)
        if a != b:
            k = next(i for i in range(min(len(a), len(b)) + 1) if i >= len(a) or i >= len(b) or a[i] != b[i])
            probs.append("%s: %s differs at line %d: b2 %r / head %r" % (
                fixture, rel, k + 1, a[k][:100] if k < len(a) else None, b[k][:100] if k < len(b) else None))
    for kind, name in notes(b2root):
        if (kind, name) not in NOTES_OK and kind != "IGNORED":
            probs.append("%s: b2 note %s %s is not allowlisted" % (fixture, kind, name))
    for kind, name in notes(hdroot):
        probs.append("%s: head note %s %s (the head replay must be clean)" % (fixture, kind, name))
    return probs


def main(b2base, hdbase):
    fixtures = sorted(d for d in os.listdir(b2base) if os.path.isdir(os.path.join(b2base, d)))
    if not fixtures:
        print("FAIL: no fixture under %s" % b2base)
        return 1
    bad = 0
    for fx in fixtures:
        probs = compare(fx, os.path.join(b2base, fx, "out"), os.path.join(hdbase, fx, "out"))
        b2rc, hdrc = rc_of(b2base, fx), rc_of(hdbase, fx)
        if hdrc not in (None, 0):
            probs.append("%s: the head replay exited %d" % (fx, hdrc))
        if b2rc not in (None, 0):
            if (fx, b2rc) in EXIT_OK:
                print("      %s: the b2 replay exited %d, as expected (%s)" % (fx, b2rc, EXIT_OK[(fx, b2rc)]))
            else:
                probs.append("%s: the b2 replay exited %d and no rule expects it" % (fx, b2rc))
        for p in probs:
            print("FAIL: %s" % p)
        if not probs:
            print("ok  : %s: b2 and head write the same, after the allowlist" % fx)
        bad += bool(probs)
    for r in RULES:
        print("      rule %-20s %-16s fired %5d time(s)  [%s]" % (r.id, r.commit, FIRED[r.id], r.reason))
    print("%s: %d fixture(s), %d with unexplained differences" % ("ok  " if not bad else "FAIL", len(fixtures), bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
