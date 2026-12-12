"""The 27 NIST StRD problems as derivative-validation providers.

Every number here comes out of `bin/paralleltestbed_CORE --derivcheck-nist`,
which evaluates through the REAL benchmarks/nist/nist_bench.c callback with the
request flags a solver would set. This file parses; it does not compute. The
one arithmetic decision it makes is which points to ask about.

THE COST CONVENTION IS f = sum(r^2), NOT half of it. `lsq_factor = 1.0` is what
tells derivcheck/verify.py to expect g = 2*J^T*r and f = r.r, which is the
GN_SSQ convention src/method_module/ls_gn.c declares for typebench "nist" and
the same 2 that benchmarks/nist/nist_bench.c puts in the gradient. A provider
that left the default 0.5 here would report a factor-of-two error in a library
that has none.

WHY THE POINTS ARE EVALUATED IN ONE BATCH. The dump mode takes a file of NP
points and answers all of them in one process; a subprocess per evaluation
would be some thousands of launches of a binary that links libpython and
OpenMPI, i.e. minutes of process startup around microseconds of arithmetic. So
the provider builds the whole point battery AND the finite-difference stencil
around it before anything is verified, asks for all of it at once, and answers
from the cache afterwards. The prediction of the stencil is an optimisation and
never a correctness condition: a point the prefetch did not foresee is fetched
on its own, with one extra call and the same answer.

WHY SOME POINTS ARE DROPPED. The NIST boxes are wide (a factor of 100 around
the certified values, and wider), and several models -- mgh10's exp(b2/(x+b3)),
bennett5's (b2+x)^(-1/b3) -- are not finite everywhere in them. The port's guard
turns such a point into f = 1e300 and the benchmark into value = DBL_MAX with
no derivatives at all, which is the correct answer and NOT a derivative to
check. A base point whose own value or whose stencil contains one of those is
therefore removed from the battery, and how many were removed is reported: a
silently shrinking battery would let a family pass by having nothing left to
verify, so a provider left with too few points fails instead.
"""
import os
import subprocess
import tempfile

import numpy as np

from ..provider import ProblemProvider
from ..points import point_battery
from ..verify import DEFAULT_SWEEP

# validation/derivcheck/providers/nist.py -> the repository root
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))

# The CORE binary is linked against python/3.9.9 while this harness runs under
# python/3.10.8 (they are mutually exclusive module loads -- see the ENVIRONMENTS
# comment at the top of validation/run_all_tests.sh). Only the subprocess needs
# the 3.9 runtime, so only the subprocess gets it: the harness's own interpreter
# is left alone.
PY39_LIB = os.environ.get("HPCOPT_PY39_LIB",
                          "/opt/cesga/2020/software/Core/python/3.9.9/lib")

# The Jacobian is checked with rel=1e-6 (derivcheck/finite_diff.py,
# central_fd_jacobian) and the gradient over DEFAULT_SWEEP. Listed here so the
# prefetch covers both even if one of those defaults moves.
JAC_REL = 1e-6

# Fewer than this many usable points and the provider reports a failure rather
# than a thin pass.
MIN_POINTS = 4


def _binary():
    b = os.environ.get("HPCOPT_BIN") or os.path.join(ROOT, "bin", "paralleltestbed_CORE")
    return os.path.abspath(b)


def _subprocess_env():
    env = dict(os.environ)
    ld = env.get("LD_LIBRARY_PATH", "")
    env["LD_LIBRARY_PATH"] = PY39_LIB + (":" + ld if ld else "")
    return env


class NistDumpError(RuntimeError):
    pass


def _parse_dump(path):
    """--derivcheck-nist output -> (meta dict, list of per-point dicts)."""
    meta = {}
    pts = []
    cur = None
    with open(path) as fh:
        for line in fh:
            tok = line.split()
            if not tok:
                continue
            key = tok[0]
            if key == "DIM":
                meta["dim"] = int(tok[1]); meta["m"] = int(tok[3]); meta["np"] = int(tok[5])
            elif key == "ID":
                meta["id"] = int(tok[1]); meta["name"] = tok[3]; meta["fbst"] = float(tok[5])
            elif key in ("LB", "UB", "XBST"):
                meta[key.lower()] = np.array([float(v) for v in tok[1:]])
            elif key == "POINT":
                cur = {"index": int(tok[1])}
                pts.append(cur)
            elif key == "STATUS":
                cur["status"] = tok[1]
            elif key in ("COST", "COSTONLY"):
                cur[key.lower()] = float(tok[1])
            elif key in ("G", "R", "J"):
                cur[key.lower()] = np.array([float(v) for v in tok[1:]])
    return meta, pts


class NistProvider(ProblemProvider):
    is_lsq = True
    is_holomorphic = False     # the dump is a process; there is no complex step
    exact_thresh = True        # analytic derivatives, not an ODE solve
    lsq_factor = 1.0           # f = sum(r^2), so g = 2*J^T*r
    # The gate the task asks for, tighter than the harness defaults (1e-6 median
    # / 1e-4 max for a gradient, 1e-5 for a Jacobian). These derivatives are
    # analytic and the models are smooth where they are evaluated at all, so the
    # central-difference agreement is expected at the 1e-9 level; 1e-6 on the
    # WORST component is a gate and not a hope.
    strict_max_rel = 1e-6

    def __init__(self, pid, n_random=8, seed=0, dump_dir=None):
        super().__init__()
        self.id = int(pid)
        self.binary = _binary()
        self.dump_dir = dump_dir or os.environ.get("NIST_DUMP_DIR") or tempfile.gettempdir()
        os.makedirs(self.dump_dir, exist_ok=True)
        self._cache = {}
        self._calls = 0          # subprocess launches, reported by the runner
        self._dropped = []

        meta = self._query()
        self.dim = meta["dim"]
        self.m = meta["m"]
        self.lb = meta["lb"]
        self.ub = meta["ub"]
        self.xbst = meta["xbst"]
        self.fbst = meta["fbst"]
        self.name = "nist_%02d_%s" % (self.id, meta["name"])

        self._battery_args = (n_random, seed)
        self._battery = self._build_battery(n_random, seed)

    # -- the binary ---------------------------------------------------------

    def _invoke(self, X):
        """X is (np, dim) or an empty array for the metadata query."""
        X = np.atleast_2d(np.asarray(X, float)) if len(X) else np.zeros((0, 0))
        tag = "nist%02d_%d" % (self.id, self._calls)
        fin = os.path.join(self.dump_dir, tag + ".in")
        fout = os.path.join(self.dump_dir, tag + ".out")
        with open(fin, "w") as fh:
            fh.write("%d %d\n" % (X.shape[0], X.shape[1] if X.shape[0] else 0))
            for row in X:
                # %.17g round-trips a double exactly, which is what makes the
                # bit-exactness the C side asserts survive the file.
                fh.write(" ".join("%.17g" % v for v in row) + "\n")
        self._calls += 1
        r = subprocess.run([self.binary, "--derivcheck-nist", str(self.id), fin, fout],
                           cwd=ROOT, env=_subprocess_env(),
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if r.returncode != 0:
            raise NistDumpError("%s --derivcheck-nist %d returned %d:\n%s\n%s"
                                % (self.binary, self.id, r.returncode,
                                   r.stdout.decode(errors="replace"),
                                   r.stderr.decode(errors="replace")))
        meta, pts = _parse_dump(fout)
        os.unlink(fin)
        os.unlink(fout)
        return meta, pts

    def _query(self):
        meta, _ = self._invoke([])
        return meta

    def _fetch(self, X):
        """Evaluate rows of X that are not cached yet."""
        want, seen = [], set()
        for x in X:
            k = x.tobytes()
            if k in self._cache or k in seen:
                continue
            seen.add(k)
            want.append(x)
        if not want:
            return
        meta, pts = self._invoke(np.array(want))
        if len(pts) != len(want):
            raise NistDumpError("asked for %d points, the dump has %d"
                                % (len(want), len(pts)))
        for x, rec in zip(want, pts):
            self._cache[x.tobytes()] = rec

    def _rec(self, x):
        x = np.ascontiguousarray(np.asarray(x, float))
        key = x.tobytes()
        rec = self._cache.get(key)
        if rec is None:
            # The prefetch did not foresee this point. Correct, just slower.
            self._fetch([x])
            rec = self._cache[key]
        return rec

    # -- the point battery --------------------------------------------------

    fd_per_component = True

    def deriv_floor(self, kind, x, ref):
        """The scale each derivative entry is judged against.

        JACOBIAN: the largest entry OF ITS COLUMN. J is consumed column by
        column -- J^T R, and the Gauss-Newton Hessian -- so an entry a hundred
        million times smaller than its column neighbours contributes nothing to
        anything, and the central difference that produced it is mostly the
        truncation error of the big entries. This is the same criterion the
        port's own test_jacobian.cpp and validation/test_nist_bench.c use
        against the complex-step golden Jacobian, so the C tests and this one
        measure the same thing.

        GRADIENT: the size of the terms the component is BUILT from,
        2 * sum_i |J_ij| |R_i|, which is |g_j| itself wherever no cancellation
        happens and much larger where it does. At a certified point the
        gradient is zero by construction: it is a sum of large terms that
        cancel, and no finite difference of the cost can resolve what is left --
        thurber's is 2.2e-02 out of terms of order 1e+04. Dividing by |g| there
        would be measuring how well finite differences cancel, not whether the
        library's gradient is right; the LSQ identity g == 2*J^T*R, checked
        exactly at the same point, is what says it is.
        """
        ref = np.asarray(ref, float)
        if kind == "jacobian":
            cols = np.abs(ref).max(axis=0)
            cols = np.where(cols > 0.0, cols, 1e-8)
            return np.tile(cols, (ref.shape[0], 1))
        R = np.abs(self.residual(x))
        J = np.abs(self.jacobian(x))
        return np.maximum(2.0 * (J.T @ R), 1e-8)

    def fd_scale(self, x):
        """THE STEP IS RELATIVE TO THE PARAMETER, NOT TO 1.

        The harness default, max(1, |x_i|), is a step of 1e-6 for a parameter
        of 4.6e-05 -- twenty times the parameter, i.e. not a derivative at all
        (see derivcheck/finite_diff.py). NIST parameters run from 1e-06 to
        1e+04 inside these boxes, so the scale is |x_i|, with a floor of a
        millionth of the box width for the components that pass through zero:
        several of these boxes contain 0 and a purely relative step would have
        no length there."""
        x = np.asarray(x, float)
        return np.maximum(np.abs(x), 1e-6 * (self.ub - self.lb))

    def _stencil(self, x):
        """Every point central_fd_grad and central_fd_jacobian will ask for."""
        out = [x]
        sc = self.fd_scale(x)
        for rel in list(DEFAULT_SWEEP) + [JAC_REL]:
            for i in range(x.size):
                h = rel * sc[i]
                xp = x.copy(); xp[i] += h
                xm = x.copy(); xm[i] -= h
                out.append(xp); out.append(xm)
        return out

    def _build_battery(self, n_random, seed):
        """The generic battery, minus the points where the model is undefined."""
        raw = point_battery(self, n_random=n_random, seed=seed)
        allpts = []
        for _, x in raw:
            allpts.extend(self._stencil(np.ascontiguousarray(np.asarray(x, float))))
        self._fetch(allpts)

        kept = []
        for label, x in raw:
            x = np.ascontiguousarray(np.asarray(x, float))
            bad = [s for s in self._stencil(x)
                   if self._rec(s).get("status") != "ok"]
            if bad:
                self._dropped.append(label)
                continue
            kept.append((label, x))
        return kept

    def own_battery(self, n_random=8, seed=0):
        """The runner's hook (derivcheck/runner.py). The battery was fixed at
        construction time, because the prefetch had to know it; the arguments
        are checked rather than ignored, so a caller that asks for a different
        battery is told it cannot have one instead of being handed this one."""
        if (n_random, seed) != self._battery_args:
            raise ValueError(
                "%s was built for n_random=%d seed=%d and the battery was "
                "prefetched for it; asked for n_random=%d seed=%d"
                % ((self.name,) + self._battery_args + (n_random, seed)))
        return list(self._battery)

    # -- the provider interface --------------------------------------------

    def cost(self, x):
        return self._rec(x)["cost"]

    def cost_only(self, x):
        """The value the SAME point gets with every compute_* flag at 0, i.e.
        through nist_c_ssr rather than through the residual route. Not part of
        the ProblemProvider interface: it exists so the identity check below can
        assert the two are the same double."""
        return self._rec(x)["costonly"]

    def residual(self, x):
        return self._rec(x)["r"]

    def jacobian(self, x):
        # The dump is COLUMN-MAJOR J[i + j*m], which is what calcj_ and fides.gn
        # read; numpy is row-major, so the order is spelled out rather than left
        # to reshape's default. A transposed Jacobian here would hide a
        # transposed Jacobian in the library.
        return self._rec(x)["j"].reshape((self.m, self.dim), order="F")

    def gradient(self, x):
        return self._rec(x)["g"]

    def hessian(self, x):
        return None            # the family computes none; callfides_ builds it

    def optimum(self):
        return self.xbst

    # -- what the report says about this provider ---------------------------

    def extra_records(self):
        """Checks that belong to this family and to no generic verifier."""
        recs = []
        usable = len(self._battery)
        recs.append({
            "kind": "battery", "name": self.name, "point": "-",
            "max_rel": 0.0, "kept": usable, "dropped": list(self._dropped),
            "passed": bool(usable >= MIN_POINTS),
        })
        worst = 0.0
        for label, x in self._battery:
            c, c0 = self.cost(x), self.cost_only(x)
            # BIT-EXACT, not close: see the header of src/derivcheck_nist.c.
            if c != c0:
                worst = max(worst, abs(c - c0) / max(abs(c), 1e-300))
        recs.append({
            "kind": "cost_route", "name": self.name, "point": "all",
            "max_rel": float(worst), "passed": bool(worst == 0.0),
        })
        # The certified value, at the certified point, with the tolerance the
        # benchmark's own VTR uses -- absolute for lanczos1-3, whose certified
        # SSR is 1e-25 and for which a relative criterion says nothing.
        f = self.cost(np.ascontiguousarray(self.xbst))
        tol = 1e-18 if 12 <= self.id <= 14 else 1e-9 * max(1.0, abs(self.fbst))
        recs.append({
            "kind": "certified", "name": self.name, "point": "xbst",
            "max_rel": float(abs(f - self.fbst)), "tol": tol,
            "passed": bool(abs(f - self.fbst) <= tol),
        })
        return recs


def make_providers(ids, n_random=8, seed=0, dump_dir=None):
    return [NistProvider(i, n_random=n_random, seed=seed, dump_dir=dump_dir)
            for i in ids]
