#!/usr/bin/env python3
"""
Task 4: consolidate the per-run results.h5 of a (problem, method) into a single
lossless HDF5 file, one group /run_<i> per run. Verifies every dataset is
reproduced before removing the individual per-run files.

Usage:
    consolidate_runs.py <consolidated.h5> <run_dir_1> [<run_dir_2> ...]
    consolidate_runs.py --glob <consolidated.h5> "<base>/run_*"

Only runs that terminated cleanly (results.h5 present and openable) are merged.
Originals are removed ONLY after the merged file is verified identical.
"""
import sys, os, glob
import numpy as np
import h5py


def collect_datasets(h5grp, prefix=""):
    """Return {path: ndarray} for every dataset under an h5py group."""
    out = {}
    def visit(name, obj):
        if isinstance(obj, h5py.Dataset):
            out[name] = np.asarray(obj[()])
    h5grp.visititems(visit)
    return out


def main():
    args = sys.argv[1:]
    if len(args) >= 2 and args[0] == "--glob":
        out_path = args[1]
        run_dirs = sorted(glob.glob(args[2]))
    else:
        out_path = args[0]
        run_dirs = args[1:]
    if not run_dirs:
        print("no run dirs given"); return 2

    # locate a results.h5 in each run dir (clean runs only)
    runs = []
    for d in run_dirs:
        h5 = d if d.endswith(".h5") else os.path.join(d, "results.h5")
        if os.path.exists(h5):
            try:
                with h5py.File(h5, "r") as _f:
                    pass
                runs.append((d, h5))
            except Exception as e:
                print(f"SKIP (unreadable, treated as crashed): {h5}  [{e}]")
        else:
            print(f"SKIP (no results.h5, treated as crashed): {d}")
    if not runs:
        print("no clean runs to consolidate"); return 3

    # build consolidated file
    with h5py.File(out_path, "w") as out:
        out.attrs["num_runs"] = len(runs)
        for i, (d, h5) in enumerate(runs, start=1):
            gname = f"run_{i}"
            with h5py.File(h5, "r") as src:
                out.copy(src["/"], gname)
                out[gname].attrs["source_dir"] = os.path.abspath(d)
    print(f"merged {len(runs)} runs -> {out_path}")

    # verify losslessly: every dataset of every source == consolidated copy
    ok = True
    with h5py.File(out_path, "r") as out:
        for i, (d, h5) in enumerate(runs, start=1):
            gname = f"run_{i}"
            with h5py.File(h5, "r") as src:
                src_ds = collect_datasets(src)
                dst_ds = collect_datasets(out[gname])
                if set(src_ds) != set(dst_ds):
                    print(f"VERIFY FAIL {gname}: dataset set differs")
                    ok = False; continue
                for k in src_ds:
                    a, b = src_ds[k], dst_ds[k]
                    if a.shape != b.shape or not np.array_equal(a, b):
                        print(f"VERIFY FAIL {gname}/{k}: data differs")
                        ok = False
    if not ok:
        print("VERIFICATION FAILED -> keeping all originals"); return 4
    print("verification OK (lossless)")

    # remove originals only after verification
    removed = 0
    for d, h5 in runs:
        try:
            os.remove(h5); removed += 1
        except OSError as e:
            print(f"could not remove {h5}: {e}")
    print(f"removed {removed} per-run results.h5 (consolidated copy retained)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
