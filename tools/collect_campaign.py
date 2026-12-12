#!/usr/bin/env python3
"""Collect best objective per problem x method x run from campaign convergence CSVs."""
import os, glob, csv, statistics, sys

BASE = sys.argv[1] if len(sys.argv) > 1 else "output/campaign_json"
PROBS = ["VEP", "PLANG", "AMIGO", "BBOB", "BBOBnoiseless"]
METHS = ["sacess", "lshade"]
# best-known / reference objective where known
REF = {"AMIGO": 1.0833e5}  # BioPreDyn B6 Jf (Villaverde et al. 2015)


def run_best(run_dir):
    """min over processors of the final BestFx in convergence_id*.csv."""
    best = None
    for f in glob.glob(os.path.join(run_dir, "**", "convergence_id*.csv"), recursive=True):
        last = None
        try:
            with open(f) as fh:
                r = csv.reader(fh)
                next(r, None)  # header
                for row in r:
                    if len(row) >= 2:
                        try:
                            last = float(row[1])
                        except ValueError:
                            pass
        except Exception:
            continue
        if last is not None:
            best = last if best is None else min(best, last)
    return best


hdr = "{:14} {:8} {:>5} {:>16} {:>16} {:>14}".format(
    "problem", "method", "runs", "best_fx", "median_fx", "reference")
print(hdr)
print("-" * 80)
for p in PROBS:
    for m in METHS:
        run_dirs = sorted(set(glob.glob("{}/{}_{}/run_*".format(BASE, p, m)) +
                              glob.glob("{}/{}_{}_*".format(BASE, p, m))))
        vals = []
        for rd in run_dirs:
            b = run_best(rd)
            if b is not None:
                vals.append(b)
        ref = REF.get(p)
        refs = "{:.4e}".format(ref) if ref is not None else "-"
        if vals:
            bf = min(vals)
            md = statistics.median(vals)
            print("{:14} {:8} {:5d} {:16.6e} {:16.6e} {:>14}".format(
                p, m, len(vals), bf, md, refs))
        else:
            print("{:14} {:8} {:5d} {:>16} {:>16} {:>14}".format(
                p, m, 0, "(no output)", "", refs))
