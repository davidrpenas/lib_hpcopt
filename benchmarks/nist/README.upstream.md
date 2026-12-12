# nist_cpp

A zero-dependency C++17 port of the 27 NIST Statistical Reference Datasets
(StRD) nonlinear regression problems originally implemented in MATLAB under
`MEIGO2-main/new_examples/NIST/nist_std/`. It exposes the same three
call modes as the MATLAB objective (`f`; `f, R`; `R, J`) through
`nist::problem`, `nist::ssr`, `nist::ssr_residuals` and
`nist::residuals_jacobian` (see `include/nist/nist.hpp`), so it can be linked
directly by a C++ optimizer or called from MATLAB through the `nist_mex` MEX
wrapper. The port is validated against the MATLAB original on six layers,
from a self-contained C++ test suite up to full end-to-end optimizer runs —
see the table below.

## Build and test (C++, no MATLAB required)

```bash
export PATH="/c/ProgramData/MATLAB/SupportPackages/R2024a/3P.instrset/mingw_w64.instrset/bin:$PATH"
CMAKE="C:/Program Files (x86)/Microsoft Visual Studio/18/BuildTools/Common7/IDE/CommonExtensions/Microsoft/CMake/CMake/bin/cmake.exe"
CTEST="C:/Program Files (x86)/Microsoft Visual Studio/18/BuildTools/Common7/IDE/CommonExtensions/Microsoft/CMake/CMake/bin/ctest.exe"

"$CMAKE" -S . -B build -G Ninja
"$CMAKE" --build build
"$CTEST" --test-dir build --output-on-failure
```

Any generator works as long as the compiler is on `PATH` (the MinGW g++
shipped with MATLAB's support package, pointed to above, is what this project
was validated with). The build sets `-ffp-contract=off` on the `nist` target
(GCC/Clang only) — this is load-bearing, not cosmetic: without it the
compiler may fuse `a*b+c` into a single-rounding FMA, which MATLAB never
does, and 1 ulp of difference in a model's fitted value can turn into orders
of magnitude of relative difference in a residual that should be near zero.
Do not remove it and do not add `-march=native` (or any flag that re-enables
contraction) to a build you intend to compare against MATLAB.

## Running the MATLAB tools

Every script under `tools/` calls `nist_load` and `MEIGO2`, which are not on
MATLAB's path by default. Run everything from `nist_cpp/` with:

```matlab
addpath(genpath('<path to MEIGO2-main>'));
addpath('tools');
addpath('mex');
```

using the `-batch` pattern:

```bash
MATLAB="C:/Program Files/MATLAB/R2024a/bin/matlab.exe"
"$MATLAB" -batch "warning('off','all'); addpath(genpath('<path to MEIGO2-main>')); addpath('tools'); addpath('mex'); <command>"
```

run with the working directory set to `nist_cpp/`.

**`MEIGO2-main/` is read-only. Never `cd` into it, and never point a working
directory inside it.** eSS2 (MEIGO's solver) drops transient files into the
current working directory during a run. If the working directory is inside
`MEIGO2-main/`, those writes land in a tree this project is not allowed to
modify. All the MATLAB tools in this repo assert this at the top of
`main()` for exactly this reason — if a tool errors with "Undefined
function", the fix is to `addpath` as shown above, never to change directory
into `MEIGO2-main/`.

## Validation layers

| Layer | What it proves | Needs MATLAB |
|---|---|---|
| 1 — Certified | Each of the 27 problems reproduces its NIST-certified SSR at the certified optimum (rel `1e-9`; abs `1e-18` for the 3 lanczos problems, whose certified SSR is below the double-precision floor for that data). | No |
| 2 — Golden file | SSR and all `m` residuals match the MATLAB original at `xbst`/`b0`/`b1`, 200 random points and ~20 pathological (out-of-bounds / guard-triggering) points per problem. | No (golden file is pre-generated; regenerating it needs MATLAB) |
| 3 — Bounds | `lb`/`ub` match `nist_load` bit-exactly. | No |
| 4 — MEX shadow mode | A MATLAB wrapper (`mex/nist_shadow.m`) evaluates both implementations at every point eSS2 actually visits during a real optimization run and returns the MATLAB value, so the trajectory can't diverge. Reports `max |ΔSSR|` and `max |ΔR|` in ulps of the value scale; criterion is ≤4 ulps. | Yes |
| 5 — MEX substitution mode | The objective is fully replaced by the MEX and 243 baseline runs (27 problems × 3 solvers × 3 seeds) are relaunched. Bit-exact replication is not achievable (MATLAB and C++ differ by ~1-2 ulps of the data scale on composite expressions), so the criterion is that no pass/fail verdict flips *against*; bit-identity is reported as evidence. | Yes |
| 6 — Jacobian vs certified_std | The analytic Jacobian reconstructs each problem's certified parameter standard deviations (an external anchor independent of the model's own math) and is cross-checked against a finite-difference golden file. | No (both goldens are pre-generated) |

`ctest` covers layers 1, 2, 3 and 6 entirely without MATLAB. Layers 4 and 5
require a MATLAB session and a full eSS2 optimization run each, so they are
run manually and their output is committed under `reference/` (e.g.
`reference/layer4_shadow.txt`).
