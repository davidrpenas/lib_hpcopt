#!/usr/bin/env python3
"""The PEtab residual convention, measured on a benchmark .so: is the cost 0.5 ||R||^2 plus a CONSTANT?

    petab_sigma_residuals.py points --bench B --out POINTS.txt [--point SPEC | --corners] [--xml FILE] [--h5 FILE]  (h5py)
    petab_sigma_residuals.py dump   --so SO --bench B --points POINTS.txt --out DUMP.npz [--grad] [--jac] [--deriv-points N]
    petab_sigma_residuals.py compare DUMP_A.npz DUMP_B.npz
    petab_sigma_residuals.py offset  DUMP.npz [--tol 1e-9]
    petab_sigma_residuals.py unfinished DUMP.npz [--min-empty N]
    petab_sigma_residuals.py jacobian DUMP.npz [--jtr-tol 1e-4]

A Gaussian negative log-likelihood is sum_i [0.5 r_i^2 + 0.5 log(2 pi sigma_i^2)]. With the noise parameters fixed
(PEtab_PL_v3_0_0 .. v3_2_0) the second term is a constant and the residual solvers (nl2sol, fides.gn) minimise the
cost; PEtab_PL_v4_0_0 ESTIMATES 17 noise parameters, the term depends on x, and with AMICI's plain residuals they
minimise another function. Its glue now asks AMICI for the sigma residuals (Model::setAddSigmaResiduals: a second
residual sqrt(2 log sigma_i + C) per measured point), after which cost - 0.5 ||R||^2 = N (0.5 log(2 pi) - C/2) is a
constant again. This tool measures that on the .so the CORE binary dlopens, through the same entry points
(validate_petab_jacobian.PetabModel), and no source of parPE or AMICI is involved.

  points   the base points of a variant: the PEtab nominal parameters, the nominal point with every coordinate
           moved by 1 % and 5 % of its box width (four seeds each), the nominal point with the noise parameters
           times 0.6 and 1.6, and two uniform in-box points; clipped to the box. One row per point.
  dump     at every point: the cost alone (evalSB_), the cost and R of the residual pass (evalSB_residuals), and
           with --grad the adjoint gradient, with --jac the Jacobian and the residuals of its own pass; saved
           bit for bit (.npz).
  compare  two dumps of the same points: every array bit for bit (a library built here against the shared one,
           and the fixed-sigma variants against themselves after the v4.0.0 glue changed).
  offset   one dump: c = cost - 0.5 ||R||^2 at every point where the residual pass returned a finite vector
           whose simulation is the cost's (|cost alone - cost of the residual pass| == 0), its spread, and with
           --grad/--jac J^T R against the adjoint gradient. PASS when the spread is <= tol * max |cost|.
  unfinished  one dump: a simulation AMICI did not finish must hand back NO residuals and NO Jacobian, not a
           vector whose unreached measured points are left at 0 (rdata.cpp creates `res` filled with 0.0 and
           invalidate() never touches it; runAmiciSimulation does not throw on an integration failure, it sets
           rdata->status). The reference is the dump's LAST point, which must simulate (points --corners writes
           the nominal point last): a residual vector of the residual pass or of the Jacobian pass with more exact
           zeros than the reference's is a truncated one, and FAILS. --min-empty N: FAIL unless at least N
           vectors are empty, i.e. the unfinished simulations the check is about were met.

  jacobian  one dump made with --jac: every point given the Jacobian pass whose residual pass finished must get a
           finite Jacobian back, and where the dump also has its adjoint gradient (--grad), the median over the
           components of |J^T Rj - g| / max(|g|, 1e-8) must be <= --jtr-tol. PEtab_PL_v4_0_0's Jacobian pass did
           not finish at the nominal point and at most points the campaign's runs reach while its sensitivities
           were in CVODES' error test (PL_4_0_0_JACOBIAN_SOLVER in the glue).

  points --corners: box corners and extreme in-box points (every coordinate at its upper bound, at its lower
           bound, 95 % and 5 % of its box, four random corners, two random near-corners at 2 %/98 %; the -1e24
           sentinel coordinates kept at the nominal value), then the nominal point LAST -- where a forward
           sensitivity solve fails (PEtab_PL_v4_0_0's Jacobian pass) and the reference of `unfinished`.

Run with the binary environment loaded (the .so needs its Ipopt/HDF5/boost libraries), from the repository root;
`points` needs h5py (the gate python).
"""
import argparse
import ctypes
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def cmd_points(a):
    import validate_petab_jacobian as V
    name, dim, xml_default, h5_default = V.BENCHES[a.bench]
    root = os.path.abspath(a.root)
    if a.point:
        # one point, spelled as validate_petab.py spells them (nominal:0.01:12345 is the v4.0.0 point
        # where the forward and the adjoint sensitivities both converge, internal note 2026-09-14-petab-v4-gradient)
        import validate_petab as G
        x0, _w, desc = G.build_point(a.point, dim, os.path.join(root, a.xml or xml_default),
                                     os.path.join(root, a.h5 or h5_default))
        with open(a.out, "w") as f:
            f.write("# %s, 1 points: %s\n" % (name, desc))
            f.write(" ".join("%.17g" % v for v in x0) + "\n")
        print("%s: %s written to %s" % (name, desc, a.out))
        return

    lb, ub = V.read_bounds(os.path.join(root, a.xml or xml_default), dim)
    nom = V.read_nominal(os.path.join(root, a.h5 or h5_default), dim)
    nom = np.where(np.isfinite(nom), nom, lb)
    width = ub - lb
    if a.corners:
        sent = (np.abs(lb) > 1e20) | (np.abs(ub) > 1e20)    # the -1e24 sentinel bounds: the nominal value
        lo, hi = np.where(sent, nom, lb), np.where(sent, nom, ub)
        w = hi - lo
        pts, tags = [hi.copy(), lo.copy(), lo + 0.95 * w, lo + 0.05 * w], \
            ["all upper", "all lower", "95% of the box", "5% of the box"]
        for seed in (1, 2, 3, 4):
            m = np.random.default_rng(seed).random(dim) < 0.5
            pts.append(np.where(m, hi, lo))
            tags.append("random corner seed %d" % seed)
        for seed in (5, 6):
            u = np.random.default_rng(seed).random(dim)
            pts.append(lo + np.where(u < 0.5, 0.02, 0.98) * w)
            tags.append("near-corner seed %d" % seed)
        pts.append(nom.copy())
        tags.append("nominal (the reference of unfinished)")
        pts = [np.clip(p, lb, ub) for p in pts]
        with open(a.out, "w") as f:
            f.write("# %s, %d points: %s\n" % (name, len(pts), "; ".join(tags)))
            for p in pts:
                f.write(" ".join("%.17g" % v for v in p) + "\n")
        print("%s: %d corner points (the nominal last) written to %s" % (name, len(pts), a.out))
        return
    pts, tags = [nom.copy()], ["nominal"]
    for frac in (0.01, 0.05):
        for seed in (1, 2, 3, 4):
            u = np.random.default_rng(seed).uniform(-1.0, 1.0, dim)
            pts.append(np.clip(nom + frac * width * u, lb, ub))
            tags.append("nominal+%g*width seed %d" % (frac, seed))
    if a.bench == 4:                              # the 17 estimated noise parameters, 277 .. 293
        for k in (0.6, 1.6):
            p = nom.copy()
            p[277:294] = np.clip(k * p[277:294], lb[277:294], ub[277:294])
            pts.append(p)
            tags.append("nominal, noise parameters x %g" % k)
    for seed in (12345, 777):
        pts.append(lb + np.random.default_rng(seed).random(dim) * width)
        tags.append("uniform in-box seed %d" % seed)
    with open(a.out, "w") as f:
        f.write("# %s, %d points: %s\n" % (name, len(pts), "; ".join(tags)))
        for p in pts:
            f.write(" ".join("%.17g" % v for v in p) + "\n")
    print("%s: %d points written to %s" % (name, len(pts), a.out))


def read_points(path):
    rows, tags = [], []
    for line in open(path):
        if line.startswith("#"):
            tags = [t.strip() for t in line.split(":", 1)[1].split(";")]
            continue
        if line.strip():
            rows.append([float(v) for v in line.split()])
    return np.array(rows), tags


def cmd_dump(a):
    import validate_petab_jacobian as V
    root = os.path.abspath(a.root)
    out_h5 = os.path.join(os.environ.get("TMPDIR", "."), "petab_sigma_out")
    model = V.PetabModel(os.path.abspath(a.so), a.bench, root, out_h5)
    cost_alone = model._fn("evalSB_", ctypes.POINTER(V.OutputFunction), V.DP)
    X, tags = read_points(a.points)
    if X.shape[1] != model.dim:
        raise SystemExit("points have %d coordinates, the model %d" % (X.shape[1], model.dim))
    d = {"X": X, "tags": np.array(tags), "f": [], "fr": [], "R": [], "g": [], "J": [], "Rj": []}
    for k, x in enumerate(X):
        xa = np.ascontiguousarray(x)
        o = cost_alone(xa.ctypes.data_as(V.DP))
        d["f"].append(o.contents.value)
        model._free_out(o)
        fr, R = model.residuals(x)
        d["fr"].append(fr)
        d["R"].append(R if R is not None else np.zeros(0))
        if a.grad and (a.deriv_points <= 0 or k < a.deriv_points):
            _, g = model.gradient(x)
            d["g"].append(g if g is not None else np.zeros(0))
        if a.jac and (a.deriv_points <= 0 or k < a.deriv_points):
            J, Rj = model.jacobian(x)
            d["J"].append(J if J is not None else np.zeros((0, 0)))
            d["Rj"].append(Rj if Rj is not None else np.zeros(0))
        print("point %2d: f %.17g  residual-pass f %.17g  size_r %d%s" %
              (k, d["f"][-1], fr, d["R"][-1].size, ("  [%s]" % tags[k]) if k < len(tags) else ""), flush=True)
    arrays = {"X": X, "tags": d["tags"], "f": np.array(d["f"]), "fr": np.array(d["fr"])}
    for key in ("R", "g", "J", "Rj"):
        for k, v in enumerate(d[key]):
            arrays["%s_%d" % (key, k)] = v
    np.savez(a.out, **arrays)
    print("dump: %d points -> %s" % (len(X), a.out))


def load(path):
    z = np.load(path, allow_pickle=False)
    return {k: z[k] for k in z.files}


def cmd_compare(a):
    A, B = load(a.a), load(a.b)
    keys = sorted(set(A) | set(B))
    bad = []
    for k in keys:
        if k == "tags":
            continue
        if k not in A or k not in B:
            bad.append("%s only in one dump" % k)
        elif A[k].shape != B[k].shape:
            bad.append("%s: shapes %s and %s" % (k, A[k].shape, B[k].shape))
        elif A[k].tobytes() != B[k].tobytes():
            nd = int(np.sum(A[k].view(np.uint64) != B[k].view(np.uint64))) if A[k].dtype == np.float64 else -1
            bad.append("%s: %d of %d values differ in their bits" % (k, nd, A[k].size))
    n = len([k for k in keys if k != "tags"])
    for b in bad:
        print("FAIL: " + b)
    print("%s: %d arrays compared, %d differ (%s vs %s)" % ("FAIL" if bad else "ok  ", n, len(bad), a.a, a.b))
    return 1 if bad else 0


def cmd_offset(a):
    D = load(a.a)
    f, fr = D["f"], D["fr"]
    tags = list(D["tags"]) if "tags" in D else []
    rows, cs, fails = [], [], 0
    for k in range(f.size):
        R = D["R_%d" % k]
        ok_r = R.size > 0 and np.all(np.isfinite(R))
        same = (f[k] == fr[k])
        c = fr[k] - 0.5 * float(R @ R) if ok_r else float("nan")
        use = ok_r and same and np.isfinite(fr[k]) and abs(fr[k]) < 1e300
        if use:
            cs.append(c)
        rows.append((k, f[k], R.size, c, use))
        print("point %2d: cost %.10g  size_r %4d  cost - 0.5||R||^2 = %.12g  %s%s" %
              (k, f[k], R.size, c, "used" if use else "NOT used (no finite R, or not the cost's simulation)",
               ("  [%s]" % tags[k]) if k < len(tags) else ""))
    if len(cs) < 2:
        print("FAIL: fewer than two points with a finite residual vector")
        return 1
    cs = np.array(cs)
    spread = float(cs.max() - cs.min())
    scale = float(np.max(np.abs(f[np.isfinite(f) & (np.abs(f) < 1e300)])))
    verdict = spread <= a.tol * scale
    print("offset: %d points, cost - 0.5||R||^2 in [%.12g, %.12g], spread %.3g = %.3g of max |cost| %.6g "
          "(tol %.1g): %s" % (cs.size, cs.min(), cs.max(), spread, spread / scale, scale, a.tol,
                              "CONSTANT" if verdict else "NOT CONSTANT"))
    if not verdict:
        fails += 1
    for k in range(f.size):
        if ("g_%d" % k) in D and ("J_%d" % k) in D and D["J_%d" % k].size and D["g_%d" % k].size:
            g, J, Rj = D["g_%d" % k], D["J_%d" % k], D["Rj_%d" % k]
            jtr = J.T @ Rj
            rel = np.abs(jtr - g) / np.maximum(np.abs(g), 1e-8)
            print("point %2d: J^T R vs the adjoint gradient: median rel %.3e, worst %.3e (component %d); "
                  "noise components 277..293 worst %.3e" %
                  (k, float(np.median(rel)), float(rel.max()), int(np.argmax(rel)),
                   float(rel[277:294].max()) if rel.size >= 294 else float("nan")))
    return 1 if fails else 0


def cmd_unfinished(a):
    D = load(a.a)
    f = D["f"]
    n = f.size
    tags = list(D["tags"]) if "tags" in D else []
    ref = D["R_%d" % (n - 1)]
    if ref.size == 0 or not np.all(np.isfinite(ref)):
        print("FAIL: the reference point (the last one) has no finite residual vector")
        return 1
    z0 = int(np.sum(ref == 0.0))
    truncated, empty = 0, 0
    for k in range(n):
        for key, what in (("R", "residual pass"), ("Rj", "Jacobian pass")):
            name = "%s_%d" % (key, k)
            if name not in D:
                continue
            v = D[name]
            if v.size == 0:
                empty += 1
                verdict = "no vector (none handed back)"
            else:
                z = int(np.sum(v == 0.0))
                verdict = "%d values, %d exact zeros" % (v.size, z)
                if z > z0:
                    truncated += 1
                    verdict += "  TRUNCATED: a simulation AMICI did not finish, passed on as residuals"
            jn = "J_%d" % k
            extra = ("  (J %d cells)" % D[jn].size) if key == "Rj" and jn in D else ""
            print("point %2d, %-13s: %s%s%s" % (k, what, verdict, extra,
                                                ("  [%s]" % tags[k]) if k < len(tags) else ""))
    print("unfinished: %d vectors truncated, %d empty; the reference has %d exact zeros (its measured points "
          "with no data)" % (truncated, empty, z0))
    if truncated:
        print("FAIL: %d residual vectors hand an unfinished simulation on as residuals" % truncated)
        return 1
    if empty < a.min_empty:
        print("FAIL: %d empty vectors, fewer than the %d unfinished simulations this check needs to meet"
              % (empty, a.min_empty))
        return 1
    print("ok  : every unfinished simulation hands back nothing, every finished one a complete vector")
    return 0


def cmd_jacobian(a):
    D = load(a.a)
    f = D["f"]
    tags = list(D["tags"]) if "tags" in D else []
    seen = fails = 0
    for k in range(f.size):
        jn = "J_%d" % k
        if jn not in D:
            continue                        # not given the Jacobian pass (--deriv-points)
        tag = ("  [%s]" % tags[k]) if k < len(tags) else ""
        R = D["R_%d" % k]
        if R.size == 0:
            print("point %2d: the residual pass did not finish here; no Jacobian is expected%s" % (k, tag))
            continue
        seen += 1
        J, Rj = D[jn], D["Rj_%d" % k]
        if J.size == 0 or Rj.size == 0:
            print("point %2d: FAIL: the residual pass finished, the Jacobian pass handed back nothing%s" % (k, tag))
            fails += 1
            continue
        if not (np.all(np.isfinite(J)) and np.all(np.isfinite(Rj))):
            print("point %2d: FAIL: the Jacobian %dx%d has non-finite values%s" % (k, J.shape[0], J.shape[1], tag))
            fails += 1
            continue
        g = D.get("g_%d" % k)
        if g is None or g.size == 0:
            print("point %2d: Jacobian %dx%d, finite; no adjoint gradient here to hold J^T R against%s" %
                  (k, J.shape[0], J.shape[1], tag))
            continue
        rel = np.abs(J.T @ Rj - g) / np.maximum(np.abs(g), 1e-8)
        med = float(np.median(rel))
        ok = med <= a.jtr_tol
        fails += 0 if ok else 1
        print("point %2d: Jacobian %dx%d, finite; J^T R vs the adjoint gradient: median rel %.3e (tol %.0e)%s, "
              "worst %.3e (component %d)%s" % (k, J.shape[0], J.shape[1], med, a.jtr_tol, "" if ok else "  FAIL",
                                              float(rel.max()), int(np.argmax(rel)), tag))
    print("jacobian: %d points given the Jacobian pass with a finished residual pass, %d failed" % (seen, fails))
    if seen == 0:
        print("FAIL: no point of the dump was given the Jacobian pass with a finished residual pass")
        return 1
    return 1 if fails else 0


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("points")
    p.add_argument("--bench", type=int, required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--xml", default=None)
    p.add_argument("--h5", default=None)
    p.add_argument("--root", default=".")
    p.add_argument("--point", default=None, help="one point only, validate_petab.py's spelling "
                                                 "(nominal:0.01:12345, random:<seed>, midpoint, zero)")
    p.add_argument("--corners", action="store_true",
                   help="box corners and extreme in-box points, the nominal point last (see unfinished)")
    p = sub.add_parser("dump")
    p.add_argument("--so", required=True)
    p.add_argument("--bench", type=int, required=True)
    p.add_argument("--points", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--grad", action="store_true")
    p.add_argument("--jac", action="store_true")
    p.add_argument("--deriv-points", type=int, default=0,
                   help="the gradient and the Jacobian at the first N points only (0: all)")
    p.add_argument("--root", default=".")
    p = sub.add_parser("compare")
    p.add_argument("a")
    p.add_argument("b")
    p = sub.add_parser("offset")
    p.add_argument("a")
    p.add_argument("--tol", type=float, default=1e-9)
    p = sub.add_parser("unfinished")
    p.add_argument("a")
    p.add_argument("--min-empty", type=int, default=0)
    p = sub.add_parser("jacobian")
    p.add_argument("a")
    p.add_argument("--jtr-tol", type=float, default=1e-4)
    a = ap.parse_args(argv[1:])
    return {"points": cmd_points, "dump": cmd_dump, "compare": cmd_compare, "offset": cmd_offset,
            "unfinished": cmd_unfinished, "jacobian": cmd_jacobian}[a.cmd](a) or 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
