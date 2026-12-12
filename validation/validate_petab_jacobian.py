#!/usr/bin/env python3
"""Per-column finite-difference check of the parPE residual Jacobian (audit D9).

The adjoint gradient of the PEtab benchmarks is validated component by component
by validation/validate_petab.py, and parPE's own PARPE_JAC_CHECK compares the
contraction J^T R against that gradient.  Neither of the two looks at a COLUMN of
J: J^T R is a projection onto R, so a column that is wrong in a direction
orthogonal to R passes both.  nl2sol.dn2gb and fides.gn use the columns
themselves, so the columns are what has to be checked.

The reference is a central finite difference of the residual VECTOR:

    FD[:, j] = ( R(x + h e_j) - R(x - h e_j) ) / (2 h)

and the error reported per column is  ||J[:,j] - FD[:,j]|| / max(||J[:,j]||, tiny).
Residuals are the direct output of the simulation, so this is a much cleaner
reference than a finite difference of the cost (which squares and sums them and
therefore amplifies the integrator noise) -- the same argument as an earlier
comparison of J with finite differences of R, applied here one column at a time.

A LADDER of step sizes is used, because no single h can tell the two error
sources apart.  A central difference carries a truncation error O(h^2) and a
noise floor that grows like 1/h, and the residuals here come out of an ADAPTIVE
integrator: perturbing x changes the step sequence CVODES chooses, so R(x+h)
carries an error that does not shrink with h.  The size of that error is measured
directly, and printed, as the drift between the residual vector of the
residual-only pass and the residual vector of the Jacobian pass at the SAME x
(same model, same point, different sensitivity settings).  At the bounds midpoint
of v3.0.0 it is ~3e-7 relative, which puts the best relative error a central
difference can reach for a column at a few times 1e-4 -- not at the 1e-15 a
hand-written formula would give.

The error of each column against h therefore traces a V: truncation-dominated on
the left, noise-dominated on the right.  A correct column shows that V and its
minimum sits on the measured floor; a wrong column plateaus at its own bias, and
no h makes it better.  The table prints the whole ladder, the minimum, the floor
implied by the measured drift, and the ratio between them, so the shape stays
visible instead of being collapsed into one number.

HOW THE MODEL IS DRIVEN
-----------------------
Not through `--derivcheck-petab`: that dump prints the cost, the gradient, the
residual vector and a FINGERPRINT of the Jacobian (sum, sum of squares, max), not
its columns, and it computes all four on every point, so each finite-difference
point would pay for the forward-sensitivity solve it does not need.  This script
therefore drives the benchmark .so directly, through exactly the entry points
src/method_module/benchmark_cellcycle_petab_dl.c resolves with dlsym:

    load_benchmark_SystemBiology(int)                      -- select the variant
    evalSB_residuals(double *, void *) -> output_function  -- residuals only
    cost_eval_petab(double *)          -> output_function  -- adjoint gradient
    evalSB_jacobian_raw(double *, double **, int *, double **, int *)

so the code under test is the production path, byte for byte the same .so the
CORE binary loads.  Nothing is rebuilt and no source is touched.

The .so is opened with RTLD_LAZY because it is meant to be dlopen'd INTO the CORE
binary and leaves lib_hpcopt's own Fortran symbols (dn2gb_, ...) undefined; none
of them is on the evaluation path, so lazy binding never has to resolve one.
RTLD_DEEPBIND is kept, matching benchmark_cellcycle_petab_dl.c, even though the
host process here is plain python+numpy with nothing to conflict against; there
is no reason to diverge from the production flags where doing so costs nothing.

USAGE
-----
    python3 validation/validate_petab_jacobian.py [--bench 0] [--columns 20]
            [--point midpoint|random] [--seed 12345] [--xml FILE] [--so FILE]

Run it from the repository root with the PEtab environment loaded:
    module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
    source env_vars_export.sh
"""

import argparse
import ctypes
import os
import re
import sys
import time

import numpy as np

# ---------------------------------------------------------------------------
# Variants, as load_benchmark_SystemBiology() numbers them.
_H5 = ("benchmarks/systemsBiology/lib_cell_cycle_petab/source/benchmarks/"
       "systemsBiology/parPE/parpe_")
BENCHES = {
    0: ("PL_v3_0_0", 143, "inputs/PEtab_PL_v3_0_0_SACESS.xml",
        _H5 + "PEtab_PL_v3_0_0/PEtab_PL_v3_0_0.h5"),
    1: ("PL_v3_0_1", 132, "inputs/PEtab_PL_v3_0_1_SACESS.xml",
        _H5 + "PEtab_PL_v3_0_1/PEtab_PL_v3_0_1.h5"),
    2: ("PL_v3_1_0", 158, "inputs/PEtab_PL_v3_1_0_SACESS.xml",
        _H5 + "PEtab_PL_v3_1_0/PEtab_PL_v3_1_0.h5"),
    3: ("PL_v3_2_0", 177, "inputs/PEtab_PL_v3_2_0_SACESS.xml",
        _H5 + "PEtab_PL_v3_2_0/PEtab_PL_v3_2_0.h5"),
    4: ("PL_v4_0_0", 294, "inputs/PEtab_PL_v4_0_0_SACESS.xml",
        _H5 + "PEtab_PL_v4_0_0_estimate_noise/PEtab_PL_v4_0_0_estimate_noise.h5"),
}

DEFAULT_SO = ("benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin/"
              "lib_cell_cycle_petab_bench.so")

# Component 38 of v3.0.0 is the one the audit recorded as 23 % off between the
# adjoint gradient and J^T R (finding D9); it is always checked, even when it
# does not make the top-K by column norm.
FOCUS_COLUMN = {0: 38}

RTLD_LAZY, RTLD_GLOBAL = 0x00001, 0x00100
# Matches production (benchmark_cellcycle_petab_dl.c:202 uses RTLD_NOW|RTLD_GLOBAL
# |RTLD_DEEPBIND); RTLD_NOW is dropped because leaving it out is why this script
# can dlopen the .so at all (see the module docstring). RTLD_DEEPBIND costs
# nothing to keep and is added when the platform provides it.
RTLD_DEEPBIND = getattr(os, "RTLD_DEEPBIND", 0)

# Verdict.  PASS_WORST is the figure the audit asked for: a column resolved by the
# finite difference may not be off by more than 1 %.  PASS_MEDIAN is 1e-3 and not
# the 1e-4 the audit proposed, because 1e-4 is BELOW the floor measured above --
# the reference itself is not that accurate, so a 1e-4 median would be a test of
# CVODES' step control and not of the Jacobian.
#
# PASS_FLOOR_RATIO is the criterion that actually has teeth, and it is what keeps
# the 1 % rule honest in both directions.  A column whose norm is far below
# ||J||_F contributes almost nothing to R and is buried in the integrator noise:
# its RELATIVE error is large at every h, not because the column is wrong but
# because the experiment cannot see it.  Such a column is reported UNMEASURABLE,
# not FAIL.  A column is FAIL only when it is both off by more than PASS_WORST
# and further from its own noise floor than PASS_FLOOR_RATIO -- a bias no step
# size removes, which is what a genuinely wrong column looks like.
PASS_MEDIAN = 1e-3
PASS_WORST = 1e-2
PASS_FLOOR_RATIO = 50.0


class OutputFunction(ctypes.Structure):
    """Mirror of the output_function struct the PEtab .so was compiled with
    (its own include/method_module/structure_paralleltestbed.h).  The field
    order differs from lib_hpcopt's own output_function, so the return value
    must not be read through that one -- the ABI seam
    benchmark_cellcycle_petab_dl.c documents."""
    _fields_ = [("value", ctypes.c_double),
                ("g", ctypes.POINTER(ctypes.c_double)),
                ("R", ctypes.POINTER(ctypes.c_double)),
                ("size_r", ctypes.c_int),
                ("J", ctypes.POINTER(ctypes.c_double)),
                ("size_j", ctypes.c_int),
                ("size_g", ctypes.c_int),
                ("gradient", ctypes.POINTER(ctypes.c_double)),
                ("size_gradient", ctypes.c_int)]


DP = ctypes.POINTER(ctypes.c_double)


class PetabModel:
    """The benchmark .so, driven through the same symbols the CORE binary uses."""

    def __init__(self, so_path, bench_id, root, out_path):
        self._libc = ctypes.CDLL("libc.so.6")
        self._libc.free.argtypes = [ctypes.c_void_p]
        self._libc.free.restype = None

        dl = ctypes.CDLL("libdl.so.2")
        dl.dlopen.restype = ctypes.c_void_p
        dl.dlopen.argtypes = [ctypes.c_char_p, ctypes.c_int]
        dl.dlsym.restype = ctypes.c_void_p
        dl.dlsym.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
        dl.dlerror.restype = ctypes.c_char_p
        self._dl = dl

        handle = dl.dlopen(so_path.encode(), RTLD_LAZY | RTLD_GLOBAL | RTLD_DEEPBIND)
        if not handle:
            raise SystemExit("dlopen(%s): %s" % (so_path, dl.dlerror()))
        self._handle = handle

        # output_h5 is a char* global; petab_dl_open() pushes the output path
        # into it before load_benchmark_SystemBiology() runs.
        self._out_buf = ctypes.create_string_buffer(out_path.encode())
        ctypes.cast(self._sym("output_h5"),
                    ctypes.POINTER(ctypes.c_void_p))[0] = ctypes.cast(
                        self._out_buf, ctypes.c_void_p)

        self._load = self._fn("load_benchmark_SystemBiology", ctypes.c_int, ctypes.c_int)
        self._res = self._fn("evalSB_residuals", ctypes.POINTER(OutputFunction),
                             DP, ctypes.c_void_p)
        self._raw = self._fn("cost_eval_petab", ctypes.POINTER(OutputFunction), DP)
        self._jac = self._fn("evalSB_jacobian_raw", None, DP,
                             ctypes.POINTER(DP), ctypes.POINTER(ctypes.c_int),
                             ctypes.POINTER(DP), ctypes.POINTER(ctypes.c_int))

        # The HDF5 problem file is opened through a relative path, exactly as
        # src/derivcheck_petab.c does it: chdir in, load, chdir back.
        cwd = os.getcwd()
        os.chdir(os.path.join(root, "benchmarks/systemsBiology/lib_cell_cycle_petab"))
        try:
            self._load(bench_id)
        finally:
            os.chdir(cwd)
        self.dim = ctypes.cast(self._sym("dim"), ctypes.POINTER(ctypes.c_int))[0]

    # -- plumbing ----------------------------------------------------------
    def _sym(self, name):
        addr = self._dl.dlsym(self._handle, name.encode())
        if not addr:
            raise SystemExit("dlsym(%s): %s" % (name, self._dl.dlerror()))
        return addr

    def _fn(self, name, restype, *argtypes):
        return ctypes.CFUNCTYPE(restype, *argtypes)(self._sym(name))

    def _free_out(self, out):
        """cost_eval_petab malloc's R and the gradient and hands ownership to the
        caller; the CORE binary frees them in deallocateoutputfunction_.  Not
        freeing them here leaks a residual vector on every evaluation."""
        if out.contents.R:
            self._libc.free(ctypes.cast(out.contents.R, ctypes.c_void_p))
        if out.contents.gradient:
            self._libc.free(ctypes.cast(out.contents.gradient, ctypes.c_void_p))
        self._libc.free(ctypes.cast(out, ctypes.c_void_p))

    # -- evaluation modes --------------------------------------------------
    def residuals(self, x):
        """One AMICI pass, no sensitivities.  Returns (cost, R), with R None when
        the point is not evaluable (size_r == 0, the convention calcr_ turns into
        NF = 0 for NL2SOL)."""
        xa = np.ascontiguousarray(x, dtype=np.float64)
        out = self._res(xa.ctypes.data_as(DP), None)
        cost, m = out.contents.value, out.contents.size_r
        R = np.ctypeslib.as_array(out.contents.R, shape=(m,)).copy() if m > 0 else None
        self._free_out(out)
        return cost, R

    def gradient(self, x):
        """Adjoint gradient (PARPE_OPTION_SOLVE=0), the same path
        benchmark_cellcycle_petab_dl.c takes when want_grad is set."""
        os.environ["PARPE_OPTION_SOLVE"] = "0"
        try:
            xa = np.ascontiguousarray(x, dtype=np.float64)
            out = self._raw(xa.ctypes.data_as(DP))
            n = out.contents.size_gradient
            g = (np.ctypeslib.as_array(out.contents.gradient, shape=(n,)).copy()
                 if n > 0 else None)
            cost = out.contents.value
            self._free_out(out)
        finally:
            os.environ["PARPE_OPTION_SOLVE"] = "1"
        return cost, g

    def jacobian(self, x):
        """Forward-sensitivity pass: J (m x dim, column-major) and the residuals
        of that SAME simulation."""
        xa = np.ascontiguousarray(x, dtype=np.float64)
        J = DP()
        sj = ctypes.c_int(0)
        R = DP()
        sr = ctypes.c_int(0)
        self._jac(xa.ctypes.data_as(DP), ctypes.byref(J), ctypes.byref(sj),
                  ctypes.byref(R), ctypes.byref(sr))
        Jm = Rv = None
        if sj.value > 0 and sr.value > 0:
            Jm = np.ctypeslib.as_array(J, shape=(sj.value,)).copy().reshape(
                (sr.value, sj.value // sr.value), order="F")
            Rv = np.ctypeslib.as_array(R, shape=(sr.value,)).copy()
        if J:
            self._libc.free(ctypes.cast(J, ctypes.c_void_p))
        if R:
            self._libc.free(ctypes.cast(R, ctypes.c_void_p))
        return Jm, Rv


def read_nominal(h5_path, dim):
    """The nominal parameter vector of the PEtab problem, in the optimisation
    scale.  It is the only base point at which every derivative of v4.0.0 exists:
    at the bounds midpoint and at random in-box points CVODES runs out of its
    10000 steps before the end of the horizon, so the forward-sensitivity pass
    returns residuals from a different simulation than the residual-only pass and
    the adjoint backward solve does not converge at all.  h5py is imported here
    and not at the top of the file so that the other base points keep working
    where it is not installed."""
    import h5py
    with h5py.File(h5_path, "r") as f:
        nominal = f["/parameters/nominalValues"][:]
    if nominal.size != dim:
        raise SystemExit("nominalValues in %s has %d entries, model dim is %d"
                         % (h5_path, nominal.size, dim))
    return np.array(nominal, dtype=float)


def read_bounds(xml_path, dim):
    """<lb>/<ub> of the SACESS input, in the optimisation (log10) space the
    solvers work in -- the same space J's columns are expressed in."""
    text = open(xml_path, encoding="latin-1").read()

    def vec(tag):
        body = re.search(r"<%s>(.*?)</%s>" % (tag, tag), text, re.S).group(1)
        return np.array([float(v) for v in body.replace("\n", " ").split(",") if v.strip()])

    lb, ub = vec("lb"), vec("ub")
    if lb.size != dim or ub.size != dim:
        raise SystemExit("bounds in %s have %d/%d entries, model dim is %d"
                         % (xml_path, lb.size, ub.size, dim))
    return lb, ub


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", type=int, default=0, help="variant id (0 = PL_v3_0_0)")
    ap.add_argument("--columns", default="20",
                    help="how many columns to check: an integer (top-K by "
                         "||J[:,j]||) or 'all'")
    ap.add_argument("--h-ladder", default="30,10,3,1,0.3,0.1,0.03,0.01",
                    help="comma-separated multipliers of the base step")
    ap.add_argument("--h-scale", choices=("abs", "box", "auto"), default="auto",
                    help="how the base step of column j is built: 'abs' is "
                         "1e-4 * max(|x_j|, 1), the rule the v3 variants are "
                         "calibrated on; 'box' is 1e-4 * (ub_j - lb_j), which is "
                         "the only one that means the same thing for every column "
                         "of v4.0.0, whose box widths span ten orders of magnitude "
                         "(2e-10 for the observable scalings). 'auto' (default) is "
                         "'box' for v4.0.0 and 'abs' for the rest, so the v3 "
                         "numbers on record stay reproducible.")
    ap.add_argument("--point", choices=("midpoint", "random", "nominal", "file"),
                    default="midpoint")
    ap.add_argument("--x0", default=None,
                    help="for --point file: a text file whose first row (not starting "
                         "with '#') is the point, as petab_sigma_residuals.py points "
                         "writes them -- the nominal point without h5py")
    ap.add_argument("--seed", type=int, default=12345, help="seed for --point random")
    ap.add_argument("--h5", default=None,
                    help="problem HDF5 that carries /parameters/nominalValues "
                         "(only read by --point nominal)")
    ap.add_argument("--xml", default=None, help="input XML that carries <lb>/<ub>")
    ap.add_argument("--so", default=None, help="benchmark .so (default: the built one)")
    ap.add_argument("--root", default=".", help="repository root")
    args = ap.parse_args()

    if args.bench not in BENCHES:
        raise SystemExit("unknown bench id %d" % args.bench)
    name, dim_expected, xml_default, h5_default = BENCHES[args.bench]
    root = os.path.abspath(args.root)
    so = os.path.abspath(args.so) if args.so else os.path.join(root, DEFAULT_SO)
    xml = os.path.join(root, args.xml) if args.xml else os.path.join(root, xml_default)
    out_path = os.path.join(os.environ.get("TMPDIR", "/tmp"), "petab_jaccheck_out")

    print("=" * 82)
    print("PEtab residual-Jacobian column check (audit D9)")
    print("  variant     : %s (bench id %d)" % (name, args.bench))
    print("  .so         : %s" % so)
    print("  input XML   : %s" % xml)
    print("=" * 82)

    t0 = time.time()
    model = PetabModel(so, args.bench, root, out_path)
    print("model loaded in %.2f s, dim = %d" % (time.time() - t0, model.dim))
    if model.dim != dim_expected:
        print("WARNING: dim %d is not the %d recorded for %s"
              % (model.dim, dim_expected, name))
    dim = model.dim

    lb, ub = read_bounds(xml, dim)
    if args.point == "midpoint":
        x0 = 0.5 * (lb + ub)
        point_desc = "bounds midpoint"
    elif args.point == "nominal":
        h5 = os.path.join(root, args.h5) if args.h5 else os.path.join(root, h5_default)
        x0 = read_nominal(h5, dim)
        # A nominal of -inf means the parameter is pinned at 0 in linear space;
        # the XML lower bound (-1e24 / -1e25) underflows to exactly the same 0
        # and, unlike -inf, can be stepped away from and printed.
        x0 = np.where(np.isfinite(x0), x0, lb)
        point_desc = "PEtab nominal parameters (%s)" % os.path.basename(h5)
    elif args.point == "file":
        if not args.x0:
            raise SystemExit("--point file needs --x0 FILE")
        rows = [l for l in open(args.x0) if l.strip() and not l.startswith("#")]
        x0 = np.array([float(v) for v in rows[0].split()])
        if x0.size != dim:
            raise SystemExit("%s: the point has %d coordinates, the model %d" % (args.x0, x0.size, dim))
        point_desc = "the first point of %s" % args.x0
    else:
        rng = np.random.default_rng(args.seed)
        x0 = lb + rng.random(dim) * (ub - lb)
        point_desc = "random in-box point, seed %d" % args.seed
    print("point       : %s" % point_desc)

    # ---- reference: the analytic Jacobian and the residuals of its own pass --
    t0 = time.time()
    J, R_j = model.jacobian(x0)
    t_jac = time.time() - t0
    if J is None:
        raise SystemExit("FAIL: the analytic Jacobian is empty at this point "
                         "(no sres); there is nothing to check.")
    m = J.shape[0]
    print("jacobian    : %d x %d in %.2f s   ||J||_F = %.6g"
          % (m, J.shape[1], t_jac, np.linalg.norm(J)))

    t0 = time.time()
    cost0, R0 = model.residuals(x0)
    t_res = time.time() - t0
    if R0 is None:
        raise SystemExit("FAIL: no residual vector at the base point.")
    print("residuals   : m = %d in %.3f s   cost = %.10g   ||R|| = %.6g"
          % (R0.size, t_res, cost0, np.linalg.norm(R0)))
    if R0.size != m:
        raise SystemExit("FAIL: residual mode returns %d residuals and the Jacobian "
                         "pass %d -- the two are not the same vector."
                         % (R0.size, m))
    drift = np.linalg.norm(R0 - R_j)
    print("R(residual mode) vs R(Jacobian pass): ||diff|| = %.3g%s"
          % (drift, "" if drift == 0.0 else "   <-- NOT the same simulation"))

    # ---- cross-check the projection the existing tooling already covers -----
    t0 = time.time()
    _, g = model.gradient(x0)
    t_grad = time.time() - t0
    colnorm = np.linalg.norm(J, axis=0)
    if g is not None and g.size == dim:
        # J^T R must use the R of J's OWN pass (R_j), not the residual-only
        # pass's R0: the two differ by `drift` (see above), and mixing a
        # sensitivity-pass J with a residual-only-pass R would add that drift
        # as spurious error on top of whatever J^T R vs g is actually testing.
        jtr = J.T @ R_j
        rel = np.abs(jtr - g) / np.maximum(np.abs(g), 1e-8)
        worst = int(np.argmax(rel))
        ratio = float(jtr @ g / (g @ g)) if g @ g > 0 else float("nan")
        print("adjoint     : %.2f s   worst |J^T R - g| / |g| = %.3e (component %d)   "
              "mean ratio = %.6f" % (t_grad, rel[worst], worst, ratio))
        # A large RELATIVE error on one component of J^T R does not by itself
        # accuse the column: J^T R is a sum of m signed products, and where the
        # sum nearly cancels, |g[j]| is many orders below the size of the terms
        # being added, so the relative error measures the cancellation and not
        # the column.  `cancel` below is |g[j]| / (||J[:,j]|| ||R||): 1 means no
        # cancellation, 1e-6 means six digits were lost before the comparison
        # was even made.  Only the column check further down can settle it.
        print("  %-5s %14s %14s %11s %11s" % ("comp", "g (adjoint)", "J^T R", "rel", "cancel"))
        for j in np.argsort(-rel)[:5]:
            scale = colnorm[j] * np.linalg.norm(R_j)
            print("  %-5d %14.6g %14.6g %11.3e %11.3e"
                  % (j, g[j], jtr[j], rel[j],
                     abs(g[j]) / scale if scale > 0 else float("nan")))
    else:
        print("adjoint     : no gradient at this point")

    # ---- choose the columns ------------------------------------------------
    order = np.argsort(-colnorm)
    if str(args.columns).lower() == "all":
        cols = list(range(dim))
        how = "all %d columns" % dim
    else:
        k = min(int(args.columns), dim)
        cols = [int(j) for j in order[:k]]
        how = "top-%d columns by ||J[:,j]||" % k
        focus = FOCUS_COLUMN.get(args.bench)
        if focus is not None and focus < dim and focus not in cols:
            cols.append(focus)
            how += " + component %d (audit D9)" % focus
    print("checking    : %s" % how)

    # ---- central finite differences, one column per step size --------------
    scales = [float(s) for s in str(args.h_ladder).split(",") if s.strip()]
    h_scale = args.h_scale
    if h_scale == "auto":
        h_scale = "box" if args.bench == 4 else "abs"
    if h_scale == "box":
        # A bound of +-1e24/1e25 is the "no bound" sentinel of these XMLs, not a
        # width; those columns keep the absolute rule (their parameter is pinned
        # at 0 in linear space anyway, so their column is empty and the top-K
        # never reaches them).
        width = ub - lb
        usable = np.isfinite(width) & (np.abs(lb) < 1e20) & (np.abs(ub) < 1e20)
        h_base = np.where(usable, 1e-4 * width, 1e-4 * np.maximum(np.abs(x0), 1.0))
    else:
        h_base = 1e-4 * np.maximum(np.abs(x0), 1.0)
    print("step        : %s (base h = %s)"
          % (h_scale, "1e-4 * box width" if h_scale == "box"
             else "1e-4 * max(|x_j|, 1)"))
    errs = {j: [] for j in cols}
    fdnorm = {j: [] for j in cols}
    n_eval = 0
    t_fd0 = time.time()
    for scale in scales:
        for j in cols:
            h = h_base[j] * scale
            xp = x0.copy()
            xp[j] += h
            xm = x0.copy()
            xm[j] -= h
            _, Rp = model.residuals(xp)
            _, Rm = model.residuals(xm)
            n_eval += 2
            if Rp is None or Rm is None or Rp.size != m or Rm.size != m:
                errs[j].append(float("nan"))
                fdnorm[j].append(float("nan"))
                continue
            fd = (Rp - Rm) / (2.0 * h)
            errs[j].append(np.linalg.norm(J[:, j] - fd) / max(colnorm[j], 1e-12))
            fdnorm[j].append(np.linalg.norm(fd))
    t_fd = time.time() - t_fd0
    print("finite diff : %d residual evaluations in %.1f s (%.3f s each)"
          % (n_eval, t_fd, t_fd / max(n_eval, 1)))

    # ---- table -------------------------------------------------------------
    # Floor implied by the measured drift: a central difference built from two
    # residual vectors that each carry an absolute error of about `drift` has an
    # error of sqrt(2)*drift/(2h) in norm, and it is reported relative to the
    # column norm, exactly as the error itself is.
    print()
    header = "%5s %13s %13s" % ("col", "||J[:,j]||", "||FD||(best)")
    for s in scales:
        header += " %10s" % ("rel(h*%g)" % s)
    header += " %10s %10s %8s  %s" % ("best", "floor", "best/fl", "verdict")
    print(header)
    print("-" * len(header))
    best, ratios, verdicts = [], [], []
    for j in cols:
        e = np.array(errs[j], dtype=float)
        has = bool(np.any(np.isfinite(e)))
        k = int(np.nanargmin(e)) if has else -1
        b = float(e[k]) if has else float("nan")
        fb = fdnorm[j][k] if has else float("nan")
        floor = (np.sqrt(2.0) * drift / (2.0 * h_base[j] * scales[k]) / max(colnorm[j], 1e-12)
                 if (has and drift > 0.0) else float("nan"))
        r = b / floor if (np.isfinite(floor) and floor > 0) else float("nan")
        best.append(b)
        ratios.append(r)
        if not has:
            verdict = "NOT EVALUABLE"
        elif b <= PASS_WORST:
            verdict = "" if b <= PASS_MEDIAN else "weak"
        elif np.isfinite(r) and r <= PASS_FLOOR_RATIO:
            verdict = "UNMEASURABLE"     # below the integrator noise at this point
        else:
            verdict = "FAIL"
        verdicts.append(verdict)
        row = "%5d %13.6g %13.6g" % (j, colnorm[j], fb)
        for v in e:
            row += " %10.3e" % v
        row += " %10.3e %10.3e %8.1f  %s" % (b, floor, r, verdict)
        print(row)

    best = np.array(best, dtype=float)
    ratios = np.array(ratios, dtype=float)
    resolved = np.array([v in ("", "weak") for v in verdicts])
    failed = [cols[i] for i, v in enumerate(verdicts) if v == "FAIL"]
    unmeas = [cols[i] for i, v in enumerate(verdicts) if v == "UNMEASURABLE"]
    noeval = [cols[i] for i, v in enumerate(verdicts) if v == "NOT EVALUABLE"]

    med = float(np.median(best[resolved])) if resolved.any() else float("nan")
    worst_i = int(np.argmax(np.where(resolved, best, -np.inf))) if resolved.any() else -1
    worst_v = float(best[worst_i]) if worst_i >= 0 else float("nan")
    fin_r = ratios[np.isfinite(ratios)]
    worst_r = float(np.max(fin_r)) if fin_r.size else float("nan")

    print("-" * len(header))
    print("columns checked  : %d   resolved by the finite difference : %d"
          % (len(cols), int(resolved.sum())))
    print("below the floor  : %d %s" % (len(unmeas), unmeas if unmeas else ""))
    print("not evaluable    : %d %s" % (len(noeval), noeval if noeval else ""))
    print("median relative error (resolved) : %.3e   (tolerance %.0e)"
          % (med, PASS_MEDIAN))
    print("worst  relative error (resolved) : %.3e   at column %d   (tolerance %.0e)"
          % (worst_v, cols[worst_i] if worst_i >= 0 else -1, PASS_WORST))
    print("worst  best/floor, all columns   : %.1f   (tolerance %.0f)"
          % (worst_r, PASS_FLOOR_RATIO))
    if failed:
        print("COLUMNS THAT ARE WRONG : %s" % failed)

    ok = (not failed and not noeval and resolved.any()
          and med <= PASS_MEDIAN and worst_v <= PASS_WORST
          and np.isfinite(worst_r) and worst_r <= PASS_FLOOR_RATIO)
    print("PETAB JACOBIAN COLUMNS: %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
