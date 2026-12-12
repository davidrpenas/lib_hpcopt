"""
Does a failed gradient still return its cost?

`validate_petab.py` reads the COST out of a separate cost-only call
(src/derivcheck_petab.c makes one before it asks for the gradient), so it cannot
show what the PRODUCTION gradient call returns when the adjoint solve does not
converge.  This does: it loads the benchmark .so directly with ctypes, sets
PARPE_OPTION_SOLVE=0 -- the gradient mode, exactly what
benchmark_cellcycle_petab_dl.c sets before calling cost_eval_petab -- and prints
the two fields that carry the answer, `value` and `size_gradient`.

The contract being checked, at a point where the v4.0.0 adjoint solve fails:

    value is FINITE  and  size_gradient == 0

i.e. "this cost, and no derivative here".  Before this was fixed the wrapper
threw, the catch wrote DBL_MAX, and a point the search can perfectly well
evaluate was reported as forbidden.  DBL_MAX with size_gradient == 0 remains the
answer for a point that is genuinely not evaluable (the sigma = 0 corner), and
`--point zero --bench 4` shows that case.

--expect is what makes this a TEST rather than a print, and it is MANDATORY:
what the right answer is depends on the point, which only the caller knows, so
there is no default that would be right.  Omitting it is a usage error (exit 2),
not a run that asserts nothing:

    --point midpoint --expect finite-nograd     (v4.0.0: the adjoint fails here)
    --point nominal:0.01:12345 --expect finite-grad   (v4.0.0: it converges here)
    --point zero --bench 4 --expect dblmax      (sigma = 0: not evaluable)

Exit 1 when the observed state is not the expected one, and always when the cost
is DBL_MAX and the gradient is non-empty, which no point may produce.  Exit 2 if
--expect is missing.

Usage:
    python3 validation/petab_gradient_absent.py --expect finite-nograd
                                                [--bench 4] [--point midpoint]
"""
import argparse
import ctypes
import os
import sys

# BEFORE THE .so IS DLOPENED, and that is the whole reason this import is here
# rather than where it is used. The benchmark .so statically links HDF5 1.8.12
# and is loaded with RTLD_GLOBAL (see DLOPEN_MODE), which publishes those
# symbols process-wide; an h5py imported AFTER that binds its C extension to
# them and dies with "ValueError: Not a datatype (not a datatype)" instead of
# reading the file. Imported first, h5py has already resolved its own HDF5 and
# the later RTLD_GLOBAL cannot reach it.
# Optional: only `--point nominal[...]` reads the HDF5 at all, and the
# interpreter that runs the CORE binary's environment (python 3.9.9) has no
# h5py. A missing h5py must therefore not stop the points that do not need it;
# read_nominal raises its own ImportError for the ones that do.
try:
    import h5py  # noqa: F401
except ImportError:
    pass

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate_petab import build_point, parse_point
from validate_petab_jacobian import BENCHES

SO = ("benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin/"
      "lib_cell_cycle_petab_bench.so")
# The .so is loaded by the CORE binary, which supplies dn2fb_/dn2gb_/misqp_ and
# friends; nothing here calls them, so the symbols must be allowed to stay
# unresolved.
DLOPEN_MODE = os.RTLD_LAZY | os.RTLD_GLOBAL

# EXACT mirror of the output_function the .so was compiled with -- the same
# layout benchmark_cellcycle_petab_dl.c mirrors, for the same reason.
class PetabRawOut(ctypes.Structure):
    _fields_ = [("value", ctypes.c_double),
                ("g", ctypes.c_void_p),
                ("R", ctypes.c_void_p),
                ("size_r", ctypes.c_int),
                ("J", ctypes.c_void_p),
                ("size_j", ctypes.c_int),
                ("size_g", ctypes.c_int),
                ("gradient", ctypes.c_void_p),
                ("size_gradient", ctypes.c_int)]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", type=int, default=4)
    ap.add_argument("--point", default=None)
    ap.add_argument("--so", default=SO)
    # REQUIRED. Without it this script printed three states as PASS and the
    # fourth through a disjunction that could not be false, so the exit code was
    # 0 whatever happened and the suite could not have noticed it going wrong.
    # argparse exits 2 on a missing required argument, which is the usage error
    # it is -- and is distinguishable from the 1 a wrong state produces.
    ap.add_argument("--expect", choices=("finite-nograd", "finite-grad", "dblmax"),
                    required=True,
                    help="the state this point must produce: finite-nograd (a "
                         "finite cost and no derivative), finite-grad (a finite "
                         "cost and a gradient), dblmax (not evaluable at all).")
    args = ap.parse_args()

    lib = ctypes.CDLL(os.path.abspath(args.so), mode=DLOPEN_MODE)
    lib.load_benchmark_SystemBiology.argtypes = [ctypes.c_int]
    lib.load_benchmark_SystemBiology.restype = ctypes.c_int
    lib.cost_eval_petab.argtypes = [ctypes.POINTER(ctypes.c_double)]
    lib.cost_eval_petab.restype = ctypes.POINTER(PetabRawOut)

    # The benchmark reads its HDF5 by a path relative to this directory, which
    # is why --derivcheck-petab chdirs here too.
    cwd = os.getcwd()
    os.chdir("benchmarks/systemsBiology/lib_cell_cycle_petab")
    lib.load_benchmark_SystemBiology(args.bench)
    os.chdir(cwd)

    dim = ctypes.c_int.in_dll(lib, "dim").value
    spec = parse_point(args.point, args.bench)
    x0, _width, desc = build_point(spec, dim, BENCHES[args.bench][2],
                                   BENCHES[args.bench][3])
    print("bench %d  dim %d" % (args.bench, dim))
    print("point = %s (%s)" % (spec, desc))

    buf = (ctypes.c_double * dim)(*[float(v) for v in x0])

    # Gradient mode. This is the production path: the dl wrapper sets exactly
    # this before calling cost_eval_petab for nlopt.LBFGS / nlopt.VAR1 / fides.
    os.environ["PARPE_OPTION_SOLVE"] = "0"
    out = lib.cost_eval_petab(buf).contents
    print("PARPE_OPTION_SOLVE=0 (gradient): value = %.10g   size_gradient = %d"
          % (out.value, out.size_gradient))

    os.environ["PARPE_OPTION_SOLVE"] = "1"
    out_c = lib.cost_eval_petab(buf).contents
    print("PARPE_OPTION_SOLVE=1 (cost only): value = %.10g   size_gradient = %d"
          % (out_c.value, out_c.size_gradient))

    DBL_MAX = sys.float_info.max
    finite = out.value < DBL_MAX
    if not finite:
        observed = "dblmax-with-gradient" if out.size_gradient else "dblmax"
    else:
        observed = "finite-grad" if out.size_gradient else "finite-nograd"
    DESC = {
        "finite-nograd": "a finite cost and no gradient",
        "finite-grad": "a finite cost and a gradient (%d entries)" % out.size_gradient,
        "dblmax": "DBL_MAX: the point is not evaluable at all",
        "dblmax-with-gradient": "DBL_MAX cost with a NON-EMPTY gradient",
    }
    print("observed: %s -- %s" % (observed, DESC[observed]))
    # The two calls must agree on the cost, or the gradient path is computing
    # something else.
    if finite and out_c.value < DBL_MAX:
        rel = abs(out.value - out_c.value) / max(abs(out_c.value), 1e-300)
        print("gradient-mode cost vs cost-only cost: rel diff %.3e" % rel)

    # This one fails whatever was expected: a cost of DBL_MAX means the point is
    # not evaluable, and a non-empty gradient at a point that is not evaluable
    # is a gradient of something the caller must not use.
    if observed == "dblmax-with-gradient":
        print("FAIL: %s -- no point may produce this" % DESC[observed])
        return 1
    if observed == args.expect:
        print("PASS: expected %s, observed %s" % (args.expect, observed))
        return 0
    print("FAIL: expected %s, observed %s" % (args.expect, observed))
    return 1


if __name__ == "__main__":
    sys.exit(main())
