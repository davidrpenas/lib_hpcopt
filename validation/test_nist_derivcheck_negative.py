"""Negative control for the NIST derivative harness: break it on purpose.

WHY THIS IS A STANDING TEST AND NOT A ONE-OFF SCRIPT. Task 7.6 relaxed the
shared verifier in four places so that it could say anything at all about this
family (validation/derivcheck/{finite_diff,verify}.py: a provider-supplied
finite-difference scale, a provider-supplied derivative floor, one step per
component, and the exclusion of an entry the differences do not resolve). Every
one of those makes the check EASIER somewhere. A gate that has been made easier
and never re-proved is a gate that has stopped meaning anything, so the proof
has to run beside it: four defects, one per property the harness claims to
check, against four problems spanning the family, through the same
`run_provider` the green gate uses.

The four defects are not arbitrary. Each is a real mistake with a name:

  ScaledGrad     the convention defect this whole family exists to prevent --
                 the gradient of sum(r^2) reported as if the cost were half of
                 it. ls_gn.c records NIST as GN_SSQ for exactly this reason.
  ScaledJac      a Jacobian off by a constant factor: the shape of a units or
                 a chain-rule slip.
  FlippedGrad    ONE component, sign flipped. The smallest defect the check
                 must still see, and the one the relaxations could plausibly
                 hide.
  TransposedJac  a row-major read of the column-major J[i + j*m] the library
                 writes. Invisible when m == n, which no NIST problem is.

16 = 4 defects x 4 ids, and every one of the 16 must come out RED. A green
verdict here is a FAILURE of this test: it means the harness would have
accepted that defect in the library.

Run from validation/ (block 5c of run_all_tests.sh):

    NIST_DUMP_DIR=$(mktemp -d) python3 test_nist_derivcheck_negative.py

$HPCOPT_BIN, when set, names the binary the provider dumps from; the provider
defaults to bin/paralleltestbed_CORE.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

from derivcheck.providers.nist import NistProvider
from derivcheck.runner import run_provider

# bennett5 (n=3, m=154, the hardest of the 27), gauss1 (n=8, m=250), misra1a
# (n=2, m=14, the smallest) and thurber (n=7, m=37, a rational model) -- the
# same four the green gate in block 5b runs, so a red line here is about the
# same points as a green line there.
IDS = [1, 7, 18, 26]


class ScaledGrad(NistProvider):
    """The gradient of sum(r^2) reported as if the cost were half of it."""

    def gradient(self, x):
        return 0.5 * super(ScaledGrad, self).gradient(x)


class ScaledJac(NistProvider):
    """A Jacobian off by a constant factor."""

    def jacobian(self, x):
        return 1.5 * super(ScaledJac, self).jacobian(x)


class FlippedGrad(NistProvider):
    """One component, sign flipped: the smallest defect the check must see."""

    def gradient(self, x):
        g = np.array(super(FlippedGrad, self).gradient(x), float)
        g[0] = -g[0]
        return g


class TransposedJac(NistProvider):
    """A row-major read of a column-major J. Only visible when m != n, which
    is every NIST problem."""

    def jacobian(self, x):
        return self._rec(x)["j"].reshape((self.m, self.dim))


DEFECTS = (ScaledGrad, ScaledJac, FlippedGrad, TransposedJac)


def main():
    dump_dir = os.environ.get("NIST_DUMP_DIR")
    expected = len(DEFECTS) * len(IDS)
    caught = 0
    missed = []

    for cls in DEFECTS:
        for pid in IDS:
            provider = cls(pid, dump_dir=dump_dir)
            res = run_provider(provider)
            records = res["records"]
            bad = [r for r in records if not r["passed"]]
            worst = max([r.get("max_rel", 0.0) for r in records] or [0.0])
            skipped = sum(1 for r in records if r.get("skipped"))
            if res["all_passed"]:
                verdict = "GREEN -- THE CHECK MISSED IT"
                missed.append("%s id %d" % (cls.__name__, pid))
            else:
                verdict = "red"
                caught += 1
            print("%-14s id %-2d %-28s max_rel=%.3e  %d failing, %d skipped"
                  % (cls.__name__, pid, verdict, worst, len(bad), skipped))

    print("negative control: %d/%d injected defects caught"
          % (caught, expected))
    if missed:
        print("NOT CAUGHT: " + ", ".join(missed))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
