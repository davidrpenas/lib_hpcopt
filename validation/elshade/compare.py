"""Compare the numbers lib_hpcopt produces with the numbers the MATLAB
reference prescribes. PASS/FAIL, exit status 0/1.

    module load python/3.10.8
    cd validation/elshade
    gfortran -O0 -o /tmp/tmu test_memory_update.f90 && /tmp/tmu   # fortran_out.txt
    python3 compare.py [fortran_file ...]

The reference is `matlab_ref.txt`; the Fortran side is read from the files named
on the command line, or from `fortran_out.txt` and `fortran_derived.txt` next to
this script when none are given. Every row of the reference must appear exactly
once across the Fortran files, and no Fortran row may be without a reference: a
driver that grows a row nobody prescribed is a FAIL, not a silent pass.

Row format, both sides:

    name v1 v2 ... vk          (k >= 1, the same k on both sides)

Tolerance, per value:

  * -1 is compared EXACTLY. It is the terminal flag of the SHADE memory
    (`eLSHADEplus.m:669-670`), not a mean: an approximate -1 means nothing.
  * every other value is compared with a RELATIVE tolerance of 1e-12. The two
    implementations do the same operations in a different order, so differences
    of the order of the ULP (~1e-16) are expected -- and nothing larger is.

Where the reference numbers come from is stated in `matlab_ref.txt` itself, row
block by row block: some are the output of a MATLAB run, some are computed by
hand from closed-form expressions in the MATLAB source, which needs no MATLAB to
evaluate.

`validation/run_all_tests.sh` block 1e rebuilds `print_fortran_values.f90`
against the shipped `common_functions.f90` and passes its fresh output here, so
the suite always compares live code. The committed `fortran_derived.txt` is the
same output, kept so that this script also runs standalone.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REFERENCE = "matlab_ref.txt"
DEFAULT_FORTRAN = ["fortran_out.txt", "fortran_derived.txt"]
TOL = 1e-12
TERMINAL = -1.0


def resolve(path):
    """Command-line paths are used as given; bare names fall back to the
    directory this script lives in, so `python3 compare.py` works from
    anywhere."""
    if os.path.isabs(path) or os.path.exists(path):
        return path
    return os.path.join(HERE, path)


def read_rows(path):
    """`name v1 ... vk` per line, # and blank lines ignored."""
    rows = {}
    with open(resolve(path)) as handle:
        for number, line in enumerate(handle, 1):
            if line.lstrip().startswith("#") or not line.strip():
                continue
            fields = line.split()
            if len(fields) < 2:
                raise SystemExit("%s:%d: a row needs a name and at least one "
                                 "value: %r" % (path, number, line.rstrip()))
            name = fields[0]
            try:
                values = [float(f) for f in fields[1:]]
            except ValueError:
                raise SystemExit("%s:%d: not a number in %r"
                                 % (path, number, line.rstrip()))
            if name in rows:
                raise SystemExit("%s:%d: row %r appears twice"
                                 % (path, number, name))
            rows[name] = values
    return rows


def read_all(paths):
    merged = {}
    for path in paths:
        for name, values in read_rows(path).items():
            if name in merged:
                raise SystemExit("row %r appears in more than one Fortran "
                                 "file" % name)
            merged[name] = values
    return merged


def row_problems(reference, produced):
    """The list of reasons this row fails; empty means it passes."""
    if len(reference) != len(produced):
        return ["%d values against %d" % (len(produced), len(reference))]
    problems = []
    for index, (want, got) in enumerate(zip(reference, produced), 1):
        if want == TERMINAL or got == TERMINAL:
            # Terminal flag: exact, never approximate.
            if want != got:
                problems.append("v%d: terminal %g against %g" % (index, want, got))
        else:
            relative = abs(want - got) / max(abs(want), 1e-300)
            if relative > TOL:
                problems.append("v%d: rel_diff=%.3g" % (index, relative))
    return problems


def render(values):
    return ", ".join("%.12g" % v for v in values)


def main(argv):
    fortran_files = argv[1:] or DEFAULT_FORTRAN
    reference = read_rows(REFERENCE)
    produced = read_all(fortran_files)

    width = max([len(n) for n in reference] + [len(n) for n in produced] + [4])
    failures = 0

    print("%-*s  %-34s %-34s %s"
          % (width, "case", "MATLAB reference", "lib_hpcopt", "verdict"))
    print("-" * (width + 78))

    for name in sorted(reference):
        if name not in produced:
            print("%-*s  %-34s %-34s MISSING from the Fortran output"
                  % (width, name, render(reference[name]), ""))
            failures += 1
            continue
        problems = row_problems(reference[name], produced[name])
        failures += bool(problems)
        print("%-*s  %-34s %-34s %s"
              % (width, name, render(reference[name]), render(produced[name]),
                 "ok" if not problems else "FAIL (" + "; ".join(problems) + ")"))

    for name in sorted(produced):
        if name not in reference:
            print("%-*s  %-34s %-34s NO REFERENCE for this row"
                  % (width, name, "", render(produced[name])))
            failures += 1

    print()
    if failures:
        print("%d of %d rows do not match the MATLAB reference"
              % (failures, len(reference)))
        return 1
    print("all %d rows match the MATLAB reference (relative tolerance %g, "
          "terminal -1 exact)" % (len(reference), TOL))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
