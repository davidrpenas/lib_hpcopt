#!/usr/bin/env python3
"""Every surviving 2024 run of P24, held to the rules of the layer that wrote it.

    check_2024_corpus.py <P24 output dir>

old_results/PL_*_sacess_<NP>_*  -> v2023 (Jan 2024, saCeSS, 12 or 48 ranks)
old_results_shade/*, PL_*shade* -> v2024 (Apr-Aug 2024, sequential shade, <verbose>1)
Logfiles and CSVs are sampled (first and last 2000 lines): the 48-rank logfiles
are hundreds of MB. A directory with no plot script is a run that was killed
before plot() and is reported as incomplete, not as a format failure.
Read-only: nothing is written under the corpus.
"""
import glob
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SACESS_NP = re.compile(r"_sacess_(\d+)_")


def nproc_of(path):
    """The rank count of a 2024 saCeSS run, from its directory name
    (PL_<version>_sacess_<NP>_<run>), or None when the name carries none.
    Not from the logfiles it holds: counting those would make the manifest's
    check of the logfile set vacuous."""
    m = SACESS_NP.search(os.path.basename(path.rstrip("/")))
    return int(m.group(1)) if m else None


def check(d, version, method, nproc):
    cmd = [sys.executable, os.path.join(HERE, "check_output_manifest.py"), d, "--version", version,
           "--method", method, "--nproc", str(nproc), "--detail", "1", "--verbose", "1", "--sample", "2000"]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout


def main(root):
    runs = []
    for d in sorted(glob.glob(os.path.join(root, "old_results", "PL_*_sacess_*"))):
        runs.append((d, "v2023", "saCeSS", nproc_of(d)))
    for d in sorted(glob.glob(os.path.join(root, "old_results_shade", "*")) + glob.glob(os.path.join(root, "PL_*shade*"))):
        runs.append((d, "v2024", "shade", 1))
    ok_n = bad_n = incomplete = 0
    for d, v, m, np_ in runs:
        if not glob.glob(os.path.join(d, "*.m")):
            incomplete += 1
            print("INCOMPLETE: %s (no plot script: killed before plot())" % d)
            continue
        rc, out = check(d, v, m, np_)
        if rc == 0:
            ok_n += 1
        else:
            bad_n += 1
            print(out.rstrip())
    print("%s: %d run directories: %d hold to their rules, %d do not, %d incomplete"
          % ("ok  " if not bad_n else "FAIL", len(runs), ok_n, bad_n, incomplete))
    return 1 if bad_n else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
