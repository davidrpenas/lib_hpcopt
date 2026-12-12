# benchmarks/nist -- the NIST StRD nonlinear-regression problems

A vendored copy of `nist_cpp`, a zero-dependency C++17 port of the 27 NIST
Statistical Reference Datasets (StRD) nonlinear-regression problems. Upstream
ported them from the MATLAB implementation under
`MEIGO2-main/new_examples/NIST/nist_std/` and validated the port against that
original on six layers; the four layers that do not need MATLAB are the test
suite vendored here.

This directory is the raw port only. The `extern "C"` seam and the framework
benchmark that make these problems reachable from lib_hpcopt are added by the
later tasks of phase 7. Nothing in `src/`, `include/` or `test/` is modified
here except the comments and the diagnostic messages, which upstream wrote in
Spanish and which were translated into English (the code is unchanged). A
future re-vendor is a straight copy followed by that translation.

## Provenance

| | |
|---|---|
| Upstream repo | `nist_cpp`, a private repository of the author (not published) |
| Commit | `593d66769bb5e1e41fe3488e5024e786168872d5` |
| Commit date | 2026-08-04 |
| Vendored on | 2026-09-14 |
| Transfer | tarball, md5 `b21af9f2204775f63510654ab2883ad9` |

The port's own top-level files are kept next to the sources, renamed so they do
not shadow this file:

- `README.upstream.md` -- the port's README (build instructions, the six
  validation layers, the MATLAB tooling it no longer ships with).
- `CMakeLists.txt.upstream` -- the port's build file, kept because the
  `nist-tests` target in the top-level `Makefile` reproduces it (flags,
  include directories, the `-D` golden paths and the two `NIST_*_IDS`
  environment variables). It is reference material: nothing builds it.

## Layout

```
include/nist/nist.hpp        public API (problem, ssr, ssr_residuals,
                             residuals_jacobian)
src/nist.cpp                 problem metadata, bounds, start points, dispatch
src/nist_models.cpp          the 27 model functions
src/nist_jacobian.cpp        the 27 analytic Jacobians
src/nist_data.hpp            embedded (x, y) data and certified values
src/nist_internal.hpp        internals shared by the three .cpp
test/*.cpp                   the nine test programs (upstream ctest suite)
test/test_harness.hpp        the check/report helpers the tests share
test/golden_reader.hpp       CSV reader for the two golden files
test/golden/*.csv            pre-generated goldens (MATLAB reference values)
```

## What was left out, and why

Upstream also carries `tools/`, `mex/` and `reference/`. None of them is
vendored (deliberate decision, not an oversight):

- `tools/` -- MATLAB scripts that regenerate the golden files and drive
  baseline MEIGO2 runs. They need MATLAB and a checkout of `MEIGO2-main`,
  neither of which this repository provides.
- `mex/` -- the MEX wrapper used by validation layers 4 and 5 (shadow mode and
  substitution mode). Same reason: it only ever runs inside MATLAB.
- `reference/` -- the committed transcripts of those two MATLAB-only layers.
  They are evidence about upstream, not inputs to any build here.

The consequence is that the goldens under `test/golden/` cannot be regenerated
from this tree. They are inputs, not outputs: treat them as fixtures and
re-vendor them from upstream if they ever need to change.

## -ffp-contract=off is load-bearing

Every object built from `benchmarks/nist/src/*.cpp` is compiled with
`-ffp-contract=off`, and the top-level `Makefile` has a dedicated pattern rule
for exactly that reason (it also keeps `FIDES_INC` out of these translation
units, which must stay zero-dependency).

Contraction fuses `a*b+c` into a single-rounding FMA. That is an
IEEE-permitted transformation, but MATLAB never applies it, and one ulp of
difference in a fitted value `yhat` turns into orders of magnitude of
*relative* difference in a residual `R = yhat - y` that nearly cancels at a
good point. Upstream measured it: with `-march=native` the suite fails 7 of its
checks; the default x86-64 target has no FMA, so without the flag the suite
passes by accident rather than by construction.

So: do not remove `-ffp-contract=off`, and do not add `-march=native` or any
other flag that re-enables contraction to these objects. The check is
mechanical --

```
objdump -d benchmarks/nist/src/nist_models.o | grep -c vfmadd    # must be 0
```

-- and the same for `nist.o` and `nist_jacobian.o`.

## Building and running the tests

```
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
source env_vars_export.sh
make nist-tests
```

from the repository root. It compiles the three library objects and the nine
test executables and runs them, printing `PASS`/`FAIL` per test and a
`k/9 passed` line; it exits non-zero if any test fails. `make clean` removes
the objects and the executables.

The three objects are also appended to `SRCCPP`, so a normal
`make BENCH=CORE` builds and links them into the framework binary.
