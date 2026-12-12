# lib_hpcopt

Parallel metaheuristics for parameter estimation and global optimization --
saCeSS, CeSS, eSSm, aCeSS_dist, hyper, saCDE, shade/eLSHADE+, coshade -- with
a set of local solvers (dhc, nl2sol dn2gb/dn2fb, NLopt, fides and fides.gn on
fides-cpp, fidesc and fidesc.gn on fidesc -- the C translation of fides 0.8.2,
vendored in `src/fidesc/` --, MISQP, CMA-ES) and these benchmark families:
BioPreDyn B1-B6 and other AMIGO models,
PEtab cell-cycle problems through parPE/AMICI, VEP brain-network problems in
Python, BBOB, NIST StRD, and user-defined problems in C or MATLAB. Written in
C, Fortran and C++, parallelised with MPI; developed and run on the CESGA
Finisterrae III cluster, which is what every path and module below assumes.

**Public repository.** The public repository is a single snapshot of the
development repository, taken on 2026-12-11: its master branch at commit
3bc22c7 plus the changes made to publish it (the text and licence changes, the
component skips of the test suite, and a few small fixes to code and tests that
came up while checking this tree). It is not kept in sync, and the development
history stays private.
The snapshot leaves out the components listed under "Components not included in the public
repository" below, and the test suite skips, by name, the checks that need
them. Licence: GPL-3.0-or-later (see "Licence" at the end, and
`THIRD_PARTY_NOTICES.md`). Comments and documents in the tree sometimes cite
internal notes by date and name (for example "internal note
2026-09-12-misqp"); those notes belong to the development history and are not
published.

`coshade` is the cooperative eLSHADE+ (collective initial population, per-worker
hyper-parameter profiles, cooperation by lineage).

# Installation

## 1. Get the tree

**From a clone of the public repository**, go first to "External
dependencies" below: a clone has the sources this repository may distribute,
but not the compiled third-party tree the binary links and dlopens (HDF5, GSL,
libxml2, NLopt, MISQP, parPE with AMICI/Ipopt/HSL, the two benchmark
libraries), nor the components listed under "Components not included in the
public repository". "What git does not track" says what of that tree is never
in git, in the development repository either.

**On the cluster**, a working copy is made from an existing, group-readable
checkout that already has that tree in place:

    bash scripts/setup_new_user.sh <source checkout> [<destination>]
    # e.g. bash scripts/setup_new_user.sh /path/to/shared/lib_hpcopt $LUSTRE/lib_hpcopt

It rsyncs the checkout minus run output, rewrites the absolute paths the parPE
build directories still carry, and builds.

## 2. Environment

Everything the build and the binary need is loaded by one script, sourced
from the repository root:

    module purge
    source env_vars_export.sh

It loads `cesga/2020 gcc/system openmpi/4.1.1_ft3 hdf5/1.12.1 boost/1.68.0
imkl/2021.3.0 python/3.9.9`, exports `PARPE` (relative to this checkout) and
puts boost, GSL, Ipopt/HSL and the python 3.9.9 library on `LD_LIBRARY_PATH`.
Source it in every shell and every job script: without it the binary stops at
start with `libpython3.9.so.1.0: cannot open shared object file`, or at the
first PEtab evaluation with a missing `libipopt.so.3`. Do not `module load`
anything on top of it -- in particular not `cesga/2020` again: reloading it
over the stack cascades unloads and leaves a shell without `grep` on the PATH.
The `module purge` first makes the script work from any starting state
(`cesga/2020` itself is sticky and survives the purge).

## 3. Build

    make BENCH=CORE            # bin/paralleltestbed_CORE, gcc/gfortran + OpenMPI

`CORE` is the one binary: the benchmark family is selected at run time by the
input file (`<typebench>`), and the AMIGO and PEtab libraries are dlopened from
fixed relative paths, so it is always run from the repository root. Other
toolchains:

    make BENCH=CORE TOOLCHAIN=gnu-seq     # sequential: ScatterSearch and shade need it
    make clean                            # always between two toolchains: the
                                          # .toolchain stamp refuses to mix objects

The Makefile still has Intel toolchains (`TOOLCHAIN=intel-mpi` and others), but
they are not supported: the vendored fidesc (`src/fidesc/`) builds with the GNU
toolchains only, and the Makefile stops with an error when an Intel one is
asked for.

A full build after `make clean` takes about half a minute on a login node
(60 compilation units, measured 2026-09-16; the vendored third-party
libraries stay built). Do not pass `-j`: the Makefile lists the Fortran modules by hand
and their order is not safe in parallel (the CMake route further down is, if
you want parallel builds). `make veryclean` also removes the vendored objects.

Rebuilding the two benchmark libraries (`libAMIGObench.so`,
`lib_cell_cycle_petab_bench.so`) is a separate step inside each benchmark tree,
described in the next section; the top-level Makefile never builds them.

## 4. Check the build

    bash validation/run_all_tests.sh              # login node, every block, 8 to 40 min
    bash validation/run_all_tests.sh --list       # the block ids
    bash validation/run_all_tests.sh --only 1uc,3,6

Several blocks (1us, 1ls, 1vt, 1la, 6f, 6g) also need the sequential binary,
and `make clean` deletes both `bin/paralleltestbed_CORE` and
`bin/paralleltestbed_CORE_gnu-seq`. So to check a build in full, build the
sequential one first, keep a copy of it outside `bin/`, build the MPI one, and
name the copy in `HPCOPT_SEQ_BIN`:

    make clean; make BENCH=CORE TOOLCHAIN=gnu-seq
    cp -p bin/paralleltestbed_CORE_gnu-seq <somewhere>/CORE_seq
    make clean; make BENCH=CORE
    HPCOPT_SEQ_BIN=<somewhere>/CORE_seq bash validation/run_all_tests.sh

Without a sequential binary those blocks print `SKIP: no sequential CORE
binary (set HPCOPT_SEQ_BIN, or build TOOLCHAIN=gnu-seq)` and what they check is
not covered.

The suite's Python checks need python 3.10 with pytest, h5py and jsonschema
4.17 (on Finisterrae III, `module load cesga/2020 gcc python/3.10.8` with the
three packages in `~/.local`; each block loads that module itself); the blocks
that run the CORE binary use the Python 3.9 of its runtime and only the
standard library. `validation/TEST_SUITE.md`, section "Environment", lists
which block needs what.

Run it from a clean login shell: every block loads its own environment, and
blocks 3 (B6 through `libAMIGObench.so`) and 6 (PEtab) run the binary you just
built. The last line of a passing run is `>>> LOGIN-NODE SUITE: ALL GREEN` (the
`FAIL:` lines printed on the way are the negative cases the suite checks do
fail). How long it takes depends on the CPU the login node gives you: 492 s
with several free cores (2026-09-16), 37 min on a login session limited to one
core (2026-12-10), where the blocks that start several MPI ranks share it. This
suite is the
gate of every change; `validation/TEST_SUITE.md` describes each block and the
queue-only layers behind them.

In a tree without one of the components listed in the next section (the
public snapshot, for one), a block or check that needs it prints
`SKIP: <component> not in this tree` and passes, and the run counts those
skips just before its last line. Presence is decided by the component's own
files, so once you put a component in place its blocks run again. With
`HPCOPT_SUITE_REQUIRE_ALL=1` every such skip is a failure instead, which is how
the gate of a complete tree runs.

# Components not included in the public repository

The public snapshot leaves out what may not be redistributed, or not yet.
Each item says where it goes in the tree, so that a copy you obtain yourself
drops into place; the test suite then runs the checks it had skipped.

What a public clone can build, once the external dependencies below are in
place (MISQP among them), is the CORE binary, which runs the BBOB, NIST and
customized problems. It cannot build either benchmark library:
`libAMIGObench.so` needs the libAMIGO kernel, and every model variant the
PEtab library compiles is one of the PLANG problems. BioPreDyn B1-B6, the
PEtab problems and the VEP problems therefore run only once you supply the
components below.

- **The libAMIGO kernel and SRES**, needed to build `libAMIGObench.so` and so
  to run any of BioPreDyn B1-B6: the directories `include/include_amigo/`,
  `include/include_SRES/`, `src/src_amigo/`, `src/src_lbode/`, `src/src_julia/`
  and `src/src_SRES/` under
  `benchmarks/systemsBiology/biopredynbench-main/source/lib/libAMIGO/`. They
  come from the AMIGO2 toolbox and were distributed with BioPreDyn-bench
  (Villaverde et al., BMC Systems Biology 9:8, 2015;
  `.../BioPredyn/B6/README.txt` names its web page), which is where to look
  for them. The CVODES sources libAMIGO compiles are included.
- **B6's ODE solvers**,
  `benchmarks/systemsBiology/biopredynbench-main/source/benchmarks/systemsBiology/BioPredyn/B6/fly/solvers.c`:
  its routines are based on "Numerical Recipes in C", whose licence does not
  allow redistributing them as source. It is part of the B6 (FlySA) sources
  that BioPreDyn-bench distributes.
- **The VEP data** read by `benchmarks/python/P*_ForwardSimulation_*.py`:
  `ExperimentalData/` (the connectome in `connectivity/` -- `weights.txt`,
  `tract_lengths.txt`, `centres.txt`, `areas.txt`,
  `average_orientations.txt`, `cortical.txt` -- the SEEG gain matrix
  `gain_inv-square.{txt,mat}` and `Vr.{npy,txt}`), `SC_nn42.npy`,
  `SC_nn84.npy`, `SC_nn162.npy`, `SC_nn400.npy`, `P5_Sim_true.npy` and
  `P6_Sim_true.npy`, all under `benchmarks/python/`. The VEP model and its
  data are those of BVEP
  (<https://github.com/ins-amu/BVEP>) and of D. R. Penas, M. Hashemi,
  V. K. Jirsa and J. R. Banga, bioRxiv 2023.11.01.565083 (2023), and its
  Zenodo record; obtain them from those sources under their terms.
- **The PLANG PEtab problems**: the five AMICI model projects
  `benchmarks/systemsBiology/lib_cell_cycle_petab/source/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v{3_0_0,3_0_1,3_1_0,3_2_0,4_0_0_estimate_noise}/`
  (generated model code and measurement data, unpublished), and every file
  that carries the problems' parameter boxes (bounds and nominal values):
  their run configurations `inputs/PEtab_PL_*` (XML and JSON twins), the named
  example `inputs/json/PLANG.json`, the campaign inputs
  `inputs/campaign_json/PLANG_*.json`, the copies under
  `benchmarks/systemsBiology/lib_cell_cycle_petab/source/inputs/` and
  `validation/petab_func/`, the bounds file
  `benchmarks/systemsBiology/lib_cell_cycle_petab/source/src/setup_benchmarks_plang.c`
  and the library's smoke driver `benchmarks/systemsBiology/lib_cell_cycle_petab/main_file.c`
  that reads it, with its build note `benchmarks/systemsBiology/lib_cell_cycle_petab/README.md`;
  the expected counts of the PLANG boxes checked by `validation/test_sampling_space.c`
  (`validation/test_sampling_space_plang.inc`); with them the jobs and campaign
  scripts that run only these problems (`validation/petab_func.sh`,
  `validation/petab_gradcheck.sh`, `validation/job_t310.sh`,
  `validation/job_t310b.sh`, `validation/job_t310fix.sh`,
  `scripts/plang_long.sh`, `scripts/plang_lshade_long.sh`). None of this is
  distributed with this repository. The generators and tests that read the
  PLANG inputs print `SKIP: PLANG problems not in this tree (...)` for those
  cases while they are absent.
- **Result fixtures of runs on the problems above**,
  `validation/fixtures/amigo/` and `validation/fixtures/output_2024/`: the
  tests that compare against them are skipped without them.
- **MISQP, required, and HSL, always supplied by you.** MISQP (Exler,
  Lehmann and Schittkowski) is licensed by its authors. The Makefile links
  `lib/misqp/gnu/libmisqp.so` into every build (`lib/misqp/intel/` would be
  the Intel toolchains', which are not supported, see section 3), and CMake asks for it with `find_package(MISQP
  REQUIRED)`, so no build of this tree works without it. HSL (the linear
  solvers Ipopt uses inside the parPE tree) is under a licence that forbids
  redistribution. GSL, which every build links, is GPL, and its terms and
  those of MISQP or HSL cannot be met together. **So no binary built from
  this tree may be distributed** (every one links MISQP), and neither may
  anything linked with HSL: distribute the source.

## External dependencies

Built or installed by you, in the places the Makefiles expect (the
development tree keeps them as untracked files at these paths):

- HDF5 1.8.12, static, under
  `benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/`
  (headers included; `lib/libhdf5.a` is yours, and so are the gfortran `.mod`
  files of its Fortran interface, which go in its `include/` directory, the
  Makefile's `HDF5_18_INC`); the CORE binary embeds it.
- GSL 1.14 under `lib/gsl-1.14/` (and the copies under the two benchmark
  trees and `BioPredyn/B6/lib64/`).
- libxml2 2.9.1 under `lib/libxml2/`.
- NLopt under `lib/nlopt/` (`lib64/libnlopt.so`).
- SUNDIALS 2.5.0 under `BioPredyn/B6/lib64/sundials-2.5.0/` (for B6), the
  reference BLAS under the benchmark trees' `lib/BLAS/` (their Makefiles build
  it).
- Python 3.9 with numpy and numba (the VEP problems are run through the
  embedded interpreter), OpenMPI, gcc/gfortran.
- OpenBLAS (`libopenblas`, found on the library path; on Finisterrae III
  it comes from the cesga/2020 software stack; every build links it with
  `-lopenblas`, and the vendored fidesc takes its BLAS/LAPACK routines from
  it). The suite's fidesc blocks were measured on OpenBLAS 0.3.12 with
  `OPENBLAS_NUM_THREADS=1`.
- parPE with AMICI, Ipopt and fides, under
  `benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/`
  (`parpe-patches/` holds the exact commit and the local patch): needed for
  the PEtab library and for the `fides.gn` local solver, which the CORE binary
  links from `parPE/ThirdParty/fides-cpp`.
- spdlog and fmt, which the Makefile links with fides-cpp (`-lspdlog -lfmt`):
  they must be the same versions `libfides.a` was compiled against (here
  spdlog 1.7.0 and fmt 7, from the cesga/2020 software stack); mixing versions
  fails at link time with an undefined `fmt::v7::detail::vformat_to`.

## What git does not track

These are never in git, in the development repository either, because of
`.gitignore`, and are needed to build or run:

- `benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/` -- the parPE +
  AMICI + Ipopt + HSL tree the PEtab library and `fides`/`fides.gn`
  (fides-cpp) are built against, 575 MB, and HSL is under a licence that
  forbids redistribution. `fidesc`/`fidesc.gn` do not need it: fidesc's
  sources are in git, under `src/fidesc/`.
  What CAN be versioned of it is in
  `benchmarks/systemsBiology/lib_cell_cycle_petab/parpe-patches/`: the exact
  upstream commit, the AMICI version really on disk, and the local patch.
- Every compiled `*.a` and `*.so`: the vendored GSL, libxml2, NLopt, MISQP
  (`lib/misqp/`, licensed separately), HDF5 1.8.12 and BLAS under the two
  benchmark trees, sundials under `BioPredyn/B6/`, and the two benchmark
  libraries themselves, `.../biopredynbench-main/source/bin/libAMIGObench.so`
  (0.8 MB) and `.../lib_cell_cycle_petab/source/bin/lib_cell_cycle_petab_bench.so`
  (52 MB). `bin/paralleltestbed_CORE` links the HDF5 1.8.12 static library
  from the first tree and `libmisqp.so` directly, and dlopens the two
  libraries by fixed relative path at run time (`src/setup_benchmarks_HPC.c`).

So a fresh `git clone` does not build `paralleltestbed_CORE`, let alone run
a PEtab or AMIGO benchmark, until that binary tree is in place. The way this
has been done so far is a tarball of the whole checkout copied between
accounts on the cluster (mode 640, group-readable, because of HSL). No binary
package is offered to anyone else (see "Licence"). Committing the `.so` files
would not help: they carry no RUNPATH,
the PEtab one needs `libipopt.so.3` and `libcoinhsl.so.2` from the parPE
tree at run time, and 52 MB per rebuild in the history is permanent.

**Rebuilding the two benchmark libraries** is done inside each tree with its
own Makefile, never by the top-level one (it never has: see the first
commit, "AMIGO dlopen architecture"):

    cd benchmarks/systemsBiology/biopredynbench-main/source && make      # BLAS, B6, bin/libAMIGObench.so
    cd benchmarks/systemsBiology/lib_cell_cycle_petab/source && make     # N2SOL, then cmake+make per model variant

The second expects the parPE tree at `../parPE` (its `PATHPARPE` is derived
from `BUILDDIR`, no longer hardcoded). Rebuilding one model variant from a
touched source was verified on 2026-09-15 (`make` in the model's `build`
directory, exit 0).

# CVODES settings of the BioPreDyn benchmarks

The integration settings of B1-B5 live in each benchmark's `load_C.mat`
(`benchmarks/systemsBiology/biopredynbench-main/source/benchmarks/systemsBiology/BioPredyn/B*/`,
group `/inputs/ivpsol`), read by `libAMIGObench.so` when the benchmark is loaded. Since
2026-10-14 they match the MATLAB BioPreDyn code of the Zenodo record R22July2026, the code
behind the published eLSHADE+ results, so that a parameter vector gets the same objective
value in both and results can be read against the papers:

| | rtol | atol | max steps | max error test fails | where the MATLAB value comes from |
|---|---|---|---|---|---|
| B1 | 1e-4 | 1e-6 | 20000 | 500 | `b1_obj.m`, its own CVODES call |
| B2 | 1e-5 | 1e-7 | 1e6 | 50 | AMIGO defaults; `b2_amigo.m` sets none |
| B3 | 1e-6 | 1e-6 | 1000 | 50 | MATLAB calls this same library and file through a mex |
| B4 | 1e-6 | 1e-6 | 1e6 | 50 | `b4_amigo.m`, steps from the AMIGO default |
| B5 | 1e-6 | 1e-3 | 1e5 | 50 | `b5_amigo.m`; maximum step size 0.01 in both |

Both codes integrate with BDF, Newton and a dense linear solver, with scalar tolerances and
stops at the input discontinuities. Before 2026-10-14 B1, B2 and B4 had 1000 steps and B1
50 error test fails: runs of those three problems before that date counted every point that
needs more steps as a failed evaluation. At the best MATLAB solutions the value is the same
either way; on 20 random B1 points 11 failed with the old limits and 2 with the new ones,
at up to 50 s per point. The environment variables `AMIGO_MAXSTEPS`, `AMIGO_RTOL` and
`AMIGO_ATOL` still override the file; `AMIGO_MAXERRFAILS` has no effect, because the reader
assigns the file value after it.

# Repository layout

- `src/`, `include/`, `benchmarks/`, `lib/` -- the library, its benchmark
  families and the vendored third-party libraries (see the section above for
  what of `benchmarks/` and `lib/` is not in git).
- `src/fidesc/` -- fidesc, the C translation of fides 0.8.2 behind the local
  solvers `fidesc` and `fidesc.gn`, copied from its own repository by
  `tools/vendor_fidesc.sh <fidesc checkout>` (commit and date in
  `src/fidesc/VENDORED.md`) and compiled with the library against its
  `-lopenblas`. Never edited here: a fidesc defect is fixed in fidesc, with a
  test, and re-vendored; `make clean` after every re-vendoring.
- `inputs/` -- every shipped input, each XML with its JSON twin next to it (same
  basename); the JSON files -- the twins, `inputs/json`, `inputs/campaign_json`
  -- and `inputs/nist` are written only by their generators in `tools/`, and
  the login suite checks that they still are.
- `validation/` -- the test suite (`run_all_tests.sh`), its unit tests, the
  derivative harness and the queue scripts of the validation layers.
- `tools/` -- input generators (`gen_json_inputs.py`, `gen_campaign_json.py`,
  `gen_nist_inputs.py`, `gen_bseries_inputs.py`), campaign collectors and
  small developer helpers (`syncheck.sh`, `extract_b6.c`).
- `scripts/` -- sbatch glue for campaigns and one-off checks
  (`campaign_array.sh`, `campaign_json_array.sh`, ...), submitted from the repository
  root; and `setup_new_user.sh`, which installs a working copy under another
  account from a group-readable one.
- `cmake/`, `CMakeLists.txt` -- the CMake description of the same build; the
  Makefile stays authoritative.

# Building with CMake

There is a second, equivalent description of the same build in `CMakeLists.txt`
and `cmake/`. **The GNU Makefile above stays authoritative**: the CMake build
writes `bin/paralleltestbed_<BENCH>_cmake`, next to the Makefile's
`bin/paralleltestbed_<BENCH>` and not over it, and every job script keeps
pointing at the Makefile binary. Which of the two becomes the build is not
decided here.

What CMake buys over the Makefile: builds **outside** the source tree (so a
`gnu-mpi` and a `gnu-seq` build can exist at the same time instead of being kept
apart by the `.toolchain` stamp), a `-j` that is actually correct because CMake
computes the Fortran module order from the sources instead of trusting the order
of a hand-maintained list, no object files written next to the sources, and
`ctest`.

## Configure, build, test

```sh
module purge
source env_vars_export.sh
module load cmake/3.25.3          # AFTER sourcing -- see the trap below

BUILD=<scratch>/cmake-build-mpi   # any directory outside the source tree
cmake -S . -B "$BUILD" -DCMAKE_TOOLCHAIN_FILE=cmake/gnu-mpi.cmake \
      -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD" -j 16

ctest --test-dir "$BUILD" --output-on-failure -L quick   # 64 cases, ~9 min
ctest --test-dir "$BUILD" --output-on-failure -L long    # 5 cases, ~20 min
```

`cmake/gnu-seq.cmake` is the other toolchain (no MPI; the two sequential methods
`ScatterSearch` and `shade` need it, the cooperative ones refuse to start in
it). `-DCMAKE_BUILD_TYPE=None` is the Makefile-equivalent build type -- the
Makefile has no optimisation level at all in `CFLAGS` -- and is what the
equivalence of the two builds was measured with; `Release` adds `-O2` and is the
daily driver.

`ctest` does not build what it tests, so the order is always `cmake --build`
then `ctest`. It is also a **subset** of `bash validation/run_all_tests.sh`,
which stays the gate.

**The trap: `module load cmake` must come last.** `env_vars_export.sh` loads
`python/3.9.9`, whose `bin/` carries a pip-installed `cmake` 3.22.0 that shadows
the module. Load `cmake/3.25.3` *after* sourcing and check `cmake --version`
before configuring. The same script also loads OpenMPI `4.1.1_ft3`, which is
what the Makefile binary links against too -- configure without sourcing it and
you get a different MPI and a binary that is not comparable.

## AddressSanitizer

```sh
ASAN=<scratch>/cmake-build-seq-asan
cmake -S . -B "$ASAN" -DCMAKE_TOOLCHAIN_FILE=cmake/gnu-seq.cmake \
      -DCMAKE_BUILD_TYPE=None -DHPCOPT_ASAN=ON -DHPCOPT_BIN_DIR="$ASAN/bin"
cmake --build "$ASAN" -j 8
```

`-DHPCOPT_ASAN=ON` adds `-fsanitize=address -fno-omit-frame-pointer -g -O1` to
the C, C++ and Fortran units and `-fsanitize=address` to every link. Use the
`gnu-seq` toolchain: one process means one leak report instead of N racing ones.
`-DHPCOPT_BIN_DIR=$ASAN/bin` keeps the sanitizer binary out of the source
`bin/`.

Running it needs `ulimit -v unlimited` (ASan reserves a ~20 TB shadow mapping)
and a node whose `/proc/sys/kernel/yama/ptrace_scope` is `0`, or LeakSanitizer
cannot stop the world and prints **no** leak report at all -- which in a log
reads exactly like a run that leaked nothing.
`validation/job_asan_seq.sh` handles both and prints `ptrace_scope` either way;
`HPCOPT_ASAN_BIN` points it at a binary other than the one in its own tree.

## Limitations, today

* **`-DHPCOPT_NIST=OFF` does not link.** `src/setup_benchmarks_HPC.c` calls
  `setup_nist_benchmark`/`nistfunction` with no `#ifdef` around the call sites,
  so the seam is referenced whether or not the option compiled it. The fix is
  source-side. Leave `HPCOPT_NIST` at `ON`.
* **`bin/nist_info` carries no `_cmake` suffix**, unlike everything else this
  build writes: `tools/gen_nist_inputs.py` hard-codes that path.
* There is no `gnu-seq` Makefile binary to compare a `gnu-seq` CMake build
  against.

Full documentation -- the module-order trap, the two HDF5 versions, the
`ctest` case list, the source-parity check and every known difference from the
Makefile: [cmake/README.md](cmake/README.md).

# Configuration
Each problem is run from an input configuration file; `inputs/` holds examples
for every benchmark family (see "Which input for which problem" below), for
instance:

$ inputs/bbob_noise_sacess.xml

For more specific details about the configuration of SaCeSS, check the manual:

$ doc/manual/DOCUMENTATION_SACESS_SOFTWARE.pdf

## JSON input

The same configuration can be written as JSON instead of XML, and the two are
meant to say exactly the same thing:

    $ mpirun -np 10 bin/paralleltestbed_CORE inputs/json/BBOB.json output/test_01

`inputs/json/BBOB.json` is the exact twin of `inputs/bbob_noise_sacess.xml`, so it
runs that input's ten repetitions (`n_run` 10); the campaign copies in
`inputs/campaign_json/` (`BBOB_sacess.json`, `BBOB_lshade.json`) run one.

There is no second parser: `src/input_module/json_input.c` converts the document
to an in-memory XML document and hands it to the single field-mapping layer both
formats reach, so every default and every `ERROR[nn]` is the same code. The
grammar mirrors the XML element for element -- an object key is an element, a key
beginning with `@` is an attribute of the enclosing element (`"@name"`), `"x"` is
the text of an element written as an object (a `<point>` with an `fx`), and an
array is either a comma-joined vector or a repeated element. Leaving a key out is
how a field is left unset; `null` is refused, naming the key.

The schema is `inputs/json/schema.json`, generated from the field whitelist in
`tools/input_fields.py`. Every shipped XML input has its JSON twin next to it
(same basename), `inputs/json/` holds five named examples and
`inputs/campaign_json/` the campaign set; `tools/gen_json_inputs.py convert
my.xml` turns any XML input of yours into its twin. `--dump-config` prints the
parsed configuration of either format as sorted `key=value` lines, so a JSON
input and its XML twin are compared with `diff`. A key beginning with `_` is a
comment; a key written twice, or an array of arrays anywhere but
`problem.point`, is refused by name.

Full documentation, including the error messages and the number formats
(`"1e10"`, Fortran `5d0`, `-inf` in a bound, the string `"default"`):
[docs/json_input.md](docs/json_input.md).

## Repeating a run

By default every random stream is seeded from the clock and the process id, so
two runs of the same input are two different experiments. Add a positive `<seed>`
inside `<run>` to pin them:

    <run>
        ...
        <seed> 12345 </seed>
        ...
    </run>

Each rank derives its own stream from that number, so the whole run repeats. Two
seeded runs of eSSm on BBOB f15, bounded by evaluations rather than by time,
produce byte-identical convergence curves once the wall-clock column is set
aside; two unseeded ones end at 1173.12 and 1240.94.

Two things stay outside its reach. A run bounded by `<maxtime>` does a different
amount of work each time, so bound by `<maxevaluation>` when you want to compare.
And with several ranks the cooperative methods migrate on message arrival order,
which no seed controls -- the streams repeat, the interleaving need not.

## The evaluation budget

What `<maxevaluation>` bounds depends on the method:

- **saCeSS and COSHADE** (since 2026-11-18): the total number of objective
  evaluations of the run over all ranks -- the number `TOTAL EVALUATIONS` and
  `/global/n_eval` report -- and since 2026-11-19 it is enforced inside an
  iteration too. Once the initial population is in, a worker admits an
  evaluation only while the run's total as it knows it -- its own count plus the
  counts the other workers send it (MPI tag 919) -- is below the budget. The
  check is an integer comparison. The worker refreshes what it knows from the
  evaluation path as the budget left shrinks: every `(E - view) / (4 W)` of its
  own evaluations, and whenever the run has had time to spend a quarter of what
  was left. A run bounded by time does neither. A refused evaluation is neither
  made nor counted as an evaluation; stdout's `EVALUATIONS REFUSED BY THE BUDGET
  GUARD` counts it. The stop is still decided between iterations: the worker
  whose view reaches the budget first trips it and tells the others, which stop
  on its signal instead of tripping too (two workers that reach the budget at
  the same instant may both trip and both refine). A worker whose view lags --
  one that evaluated nothing for seconds while the others spent the budget, so
  that their counts never reached it -- also refuses from its next refresh on
  once any other rank has stopped the run (it reads the stop signal there, and
  before a local search once it has refreshed; a run bounded by time never
  refreshes, so it never reads it and keeps every search). A run therefore ends
  above the budget only by:
  - the initial population, when it alone exceeds the budget: it is never cut
    (COSHADE's `NP0 = 18 * nvar` over all ranks, unless `<maxtime>` caps it);
  - what the workers evaluated before they learned that the budget was spent:
    a few evaluations per worker when the workers progress at similar rates,
    more when one is much slower or faster than the others, and on many ranks
    at high dimension (below);
  - the local searches already started, each capped to its worker's share of
    what was left when it started; until a search ends, the other workers do
    not see what it spends;
  - the final refinement of each worker that tripped the stop, which keeps its
    whole `<evalmax>` (COSHADE: the profile's `local_max_evals`, up to 100
    times the dimension) and is not capped by the budget.

  `LSBUDGET_GLOBAL=0` turns the bound off along with the rest of the budget
  guard. Measured on 2026-11-19, against master 3d44cf7 (the run's total,
  stopped between iterations only: a worker finished its iteration past the
  budget); n_eval, and the count before the final refinement where it differs:

  | case | before | now |
  |---|---|---|
  | saCeSS, BBOB f4, dimension 300, budget 3000, 4 ranks (3 seeds) | 5770-5772 (1.92 E) | 3045-3114 (1.02-1.04 E) |
  | the same, budget 300, below the initial population of 315 | 3241-3246 | 316: the initial population and the refinement's re-evaluation |
  | COSHADE, BBOB f3, dimension 200, budget 5000, 4 ranks, `NP0` 3600 | 16400-31869; 14400 before the refinement | 5202-22471; 5002 before it |
  | COSHADE, f3, dimension 100, budget 1000, 4 ranks, `NP0` 1800 | 8200-17200; 7200 before the refinement | 1900-11711; 1800 before it |
  | saCeSS, f4, dimension 1759, budget 3e4, 12 ranks (12 runs) | 140869-140984 (4.70 E) in 1013-1103 s | 30181-30535 (1.01-1.02 E) in 22-27 s on 12 cores |
  | COSHADE, f3, dimension 1759, budget 2e4, 12 ranks, `NP0` 31662 | not finished after 40 minutes | 33421-186122; 31662 (1.58 E) before the refinement; 28-466 s |

  Dimension 1759 is B1's size (BBOB built with `DIM_MAX` raised to 2048). Master
  f5f2961, which refused each worker's evaluations past `<maxevaluation> / W`,
  spent 29997 on that saCeSS input in 288-325 s, and 21816 on the COSHADE one in
  23 s, its final refinement refused. Before the gate read the stop signal the
  same saCeSS input ended at 1.02-1.18 E (30501-35395; 1.16-1.17 E in two of three
  seeds again on 2026-11-19, against 1.01-1.02 E with it, 12 runs), the excess
  mostly in what the gate admitted (0.13-0.15 E), not in local searches (under
  0.04 E): one worker evaluated nothing for 12-15 s after its open, its view of
  the others stayed thousands below the run's total, and it admitted its whole
  iteration after the others had stopped. The COSHADE rows above the count
  before the refinement are its uncapped final refinement, up to `local_max_evals` (100 x 1759 at dimension
  1759). When the budget is small against the refinement, the refinement is
  most of the run: block 1cc's input (BBOB, dimension 10, `NP0` 180) with a
  budget of 100 on 3 ranks ends at 1180 in every run -- the initial population
  of 180, after which nothing is admitted, and rank 1's final refinement of
  1000, its `local_max_evals` -- where it ended at 640-1640, as which worker
  tripped the stop and how many varied (147-247 on master f5f2961).

  Each local search gets at most its worker's share of what is left,
  `ceil((E - view) / W)`: its `<evalmax>` (COSHADE: `local_max_evals`) becomes
  the share whenever the share is smaller. That is not only near the end: with
  the campaign templates' `<evalmax>` 10000 and a budget of 2e4 on 4 ranks the
  share is below it from the first search (`capped 10000 -> 6622` under
  `HPCOPT_BUDGET_DEBUG=1`). A search is skipped when the share is below what its
  solver runs with (200 for nl2sol.dn2gb, `3*(p+2)` for nl2sol.dn2fb,
  `3*(ncont+1)` for misqp), which on a budget per worker that small holds from the
  first search too. A search configured uncapped (`<evalmax>` 0 for NLopt or
  misqp) is not capped by the share. While a search runs, the other workers'
  gates do not see its evaluations: on BBOB f15, dimension 10, with that
  `<evalmax>` and budget, saCeSS with dhc ended at 1.01-1.36 of the budget (1.04-1.13
  in five repeats of the 1.36 seed on an idle node; before, 1.01-1.20), and
  COSHADE at 1.00-1.06.

  In block 1me's input (BBOB f15, dimension 10, a budget of 3000, `<evalmax>`
  300, 2-4 ranks, 12 runs of each method) one iteration is small against the
  budget, and the bound changes little: saCeSS ends at 1.00-1.09 of the budget
  (before, 1.00-1.17) and COSHADE at 1.00-1.41 (before, 1.03-1.42), at most 1.14
  before its final refinement (the rest is the refinement of a worker whose
  `local_max_evals` is 1000). Until 2026-11-18 each worker stopped on
  `own count * workers`, which ignores what the other workers did: master
  f5f2961's binary, on the same input (`<iterprint>` aside) at 2-4 ranks, ended
  saCeSS at 0.45-1.00 of the budget, always below it (7 runs), and COSHADE at
  0.69-1.46 (6 runs).
- **CeSS, aCeSS_dist, eSSm, hyper and saCDE**: unchanged, a per-rank
  extrapolation -- each rank stops when its own count times the number of ranks
  that evaluate reaches the budget, so the run's total is not bounded by it.
  These methods cooperate on message arrival order, so what a run spends varies
  from run to run (table below). CeSS with a C local solver overshoots most: a
  CeSS worker that has stopped keeps calling the final refinement on every
  iteration until the migration step ends its loop (`cess.f90`: each iteration
  calls `finalize_algorithm` with the rank's own `fin`, and the loop ends only on
  the migration step's `stopfin`), which is outside what this change touches.
- **Sequential runs** (ScatterSearch, shade): the run's own count.

The unchanged methods, checked against master on 2026-11-18 with this change's
binary (BBOB f15, dimension 10, seed 12345, budget E = 3000, `<evalmax>` 300,
`<vtr>` -1e30, `<maxtime>` 1e12, `<iterprint>` 1; the MPI methods on 3 ranks of
a login node, 4 runs per binary, interleaved; the sequential ones 2), as n_eval,
min-max (n_eval / E):

| method | master f5f2961 | this change |
|---|---|---|
| CeSS, dhc | 2103 (0.70) every run | 2103 (0.70) every run |
| CeSS, nlopt.SBPLX | 163179-177879 (54.4-59.3) | 163179-169779 (54.4-56.6) |
| aCeSS_dist | 1771-2619 (0.59-0.87) | 1302-2505 (0.43-0.83) |
| eSSm | 1274-2150 (0.42-0.72) | 1274-2085 (0.42-0.69) |
| hyper | 1642-2467 (0.55-0.82) | 1642-2690 (0.55-0.90) |
| saCDE | 2457-2870 (0.82-0.96) | 1624-2861 (0.54-0.95) |
| ScatterSearch, sequential | 3365 (1.12) every run | 3365 (1.12) every run |
| shade, sequential, `<local_solvers>` dhc,nlopt.SBPLX | 3303 (1.10) every run | 3303 (1.10) every run |

The sequential counts are identical (shade with `<solver>` dhc alone instead
of the pair spends 3539 (1.18) on master f5f2961, on master 3d44cf7 and with
the bound inside an iteration alike). The MPI runs stop the same way (the same
stop banners on both binaries, refused-evaluation counts of the same order, no
count exchange), and
spread as much on master as with this change: what such a run spends follows
the arrival order of its messages, which changes with the load of the node.
Over all 33 runs of the CeSS + nlopt.SBPLX input on 2026-11-18 (17 on master's
binary, 16 on builds of this change), the run spent 6.3-59.3 times the budget
on both, 31 of them 20-59 times.

Details: [docs/output_formats.md](docs/output_formats.md), "`/global/n_eval`".

## The log scale

`<log_scale> 1` (every shipped template) draws NEW points spread over orders of magnitude, and does nothing else.
For each variable the generators draw in `[log lb, log ub]` when `lb > 0`, in `[log eps, log ub]` when `lb == 0`
(eps = 2.2e-16, MEIGO's rule), and, when `lb < 0`, in the log box of the variable shifted by `1 - lb`; a variable
whose log box comes out empty, inverted or not finite is drawn linearly, and rank 0 says so once
(`WARNING: log_scale: ...`). `<log_scale> 0` draws every variable uniformly in `[lb, ub]`. A bound that is not
finite cannot be sampled at all, and the run stops with ERROR[61] naming the variable.

Once a point exists -- initial population, reference set, archive, combination and mutation, bound handling,
local searches, MPI messages, evaluations and every output -- it is in the problem's own coordinates. Until
2026-10 a problem with a negative lower bound was searched in translated coordinates and the sequential eSS and
eLSHADE+ wrote their `x` translated; the `translation` attribute of results.h5/results.json now means only that
some variable is shifted for sampling. `HPCOPT_CHECK_BOX=1` ends a run with ERROR[60] if a point outside `[lb, ub]`
ever reaches the objective or a local solver.

`<log_search> 1` (inside `<run>`, next to `<log_scale>`; absent means 0) is the log variant of ScatterSearch and
shade (internal note 2026-10-20-log-search-design). New points are drawn exactly as above, but
each one stays in the coordinates it was drawn in -- `log(x + shift)` for a variable drawn in log, `x` for one drawn
linearly -- and the whole method works there with the sampling box as its box: reference set and population,
combination and go-beyond, DE mutation, the archive and the bound rules, the distance filters, and the local search,
which starts from the method's point, keeps its iterates in the same space and evaluates through the map to natural
`x` (every local solver of the input's list: `dhc`, `nl2sol.dn2gb`, `nl2sol.dn2fb`, `misqp`, the five NLopt ones,
`cmaes`, `fides`, `fides.gn`, `fidesc` and `fidesc.gn`; a gradient or Jacobian is turned into one with respect to the
log coordinates by the chain rule). Only the objective and the outputs see natural `x`: every `x` a run writes is
natural, as in the default variant. The setup refuses what the log variant cannot run -- another method, `<log_scale>`
0, or integer variables, with ERROR[66]; a local solver off that list, which no input can name, with ERROR[67] -- and a run of the log variant says
so on stdout (`* LOG SEARCH ENABLED: ...`) and records `log_search` 1 in results.h5/results.json.

## Output formats

Three independent switches inside `<run>` decide what a run leaves on disk:

    <detail_output> 1 </detail_output>   <!-- the CSVs, the .m scripts, logfile_id<N> -->
    <hdf5_output>   1 </hdf5_output>     <!-- one results.h5   for the whole run -->
    <json_output>   1 </json_output>     <!-- one results.json for the whole run -->

`<output>` is still accepted as the old name for `<detail_output>`. All three
default to 0; `HPCOPT_HDF5=1` / `HPCOPT_JSON=1` are the fallback when the input
asks for neither.

`results.h5` and `results.json` are the same run written twice: rank 0 merges one
part per rank into one self-contained file holding the run configuration, the
run-wide best (`/global`), and per rank the improvement curve, the best point,
the four CSVs embedded column by column and the logfile. With
`<detail_output> 0` the per-rank files are deleted once every requested format
has merged every rank -- and only then.

The two carry the same information, which is checked rather than asserted:
`validation/compare_json_h5.py` walks both files field by field in both
directions, and suite blocks 1v-1y run it unattended. Doubles are compared
exactly.

    module load cesga/2020 gcc python/3.10.8
    python3 validation/compare_json_h5.py <run directory>

Full documentation -- the HDF5 schema, the JSON layout, the drop rule, the `null`
convention, the four documented divergences between the formats, and how to load
either in Python (`json`, `h5py`) or MATLAB (`jsondecode`, `h5read`):
[docs/output_formats.md](docs/output_formats.md).

**The value a run had found by its `<maxtime>`** is in the anytime record: every
new best a rank evaluates, recorded at the moment the objective returns it, as
`(time, n_eval, fx)` on the clock the method stops on -- `/worker_N/anytime` in
results.h5, `workers[k].anytime` in results.json, and `anytime_id<N>.csv` in the run
directory, flushed per row, so a run killed by the queue still leaves it. Use it,
not the per-iteration convergence curve, to cut a run at a time limit (one eSS
iteration on AMIGO B1 outlasts a 3-hour budget): a run is credited only with the
cost evaluations it made by `<maxtime>`. Details and a reader:
[docs/output_formats.md](docs/output_formats.md), "The anytime record".

## eLSHADE+'s initial population (experimental)

`shade` starts from `18*nvar` individuals, the eLSHADE+ rule, and that is not an
input field on purpose. For experiments, `HPCOPT_SHADE_NP0=<n>` in the environment
replaces it for `shade` only (COSHADE keeps its own rule; any other method says on
stdout that it ignores the variable):

    HPCOPT_SHADE_NP0=100 <sequential binary> input.xml out/

`<n>` must be a decimal integer from 4 (the size LPSR shrinks to) to 10^9; anything
else stops the run at setup with ERROR[68]. The run says `NP0 = 100 (HPCOPT_SHADE_NP0)`
on stdout and in `logfile_id0`, and results.h5/results.json record `shade_np0` (root
attribute / `run` key) -- absent whenever the rule held. Unset, nothing changes.

# Run

    source env_vars_export.sh          # once per shell -- see Installation, 2.
    mkdir -p output/b2_01
    mpirun -np 10 bin/paralleltestbed_CORE inputs/AMIGO/TEMPLATE_B2_SACESS.xml output/b2_01

The two arguments are the input file (XML, or JSON as described under "JSON
input") and the output directory, which must exist. Always run from the
repository root: the binary opens `lib/misqp/gnu/libmisqp.so`, the two
benchmark libraries and the B6 data by paths relative to the working
directory. `-np` is the number of MPI ranks: the cooperative methods (saCeSS,
aCeSS_dist, saCDE, coshade, hyper) use rank 0 as master and the others as
islands, so give them at least two ranks -- the validation runs use 3 to 10.
The sequential methods (ScatterSearch, shade) need the `gnu-seq` binary and
no `mpirun`.

## Which input for which problem

The `<typebench>` element selects the benchmark family and `<id>` the problem
inside it; the shipped inputs cover every family:

| Family | `<typebench>` | Example inputs |
|---|---|---|
| BioPreDyn B1-B6, circadian, NF-kB (AMIGO `.so`) | `systemBiology_AMIGO` | `inputs/AMIGO/TEMPLATE_B{1..6}_{SACESS,SACDE,SACMM,COSHADE,SHADE}.xml`, `inputs/AMIGO/TEMPLATE_Nfkb.xml` |
| PEtab cell cycle (parPE/AMICI `.so`) | `systemBiology_PETAB` | `inputs/PEtab_PL_v{3_0_0,3_0_1,3_1_0,3_2_0,4_0_0}_SACESS*.xml` (not in the public snapshot) |
| VEP brain-network models (Python) | `pythonNLP` | `inputs/Python_P1.xml` .. `inputs/Python_P6.xml` |
| BBOB, noiseless or noisy, one function or the suite | `noiselessBBOB`, `noiseBBOB`, `noiselessBBOB_suite`, `noiseBBOB_suite` | `inputs/bbob_noiseless_sacess.xml`, `inputs/bbob_noise_sacess.xml` |
| NIST StRD | `nist`, `nist_suite` | `inputs/nist/*.xml`, `inputs/nist_suite.xml` |
| Your own problem in C (`benchmarks/customized/`) | `customized` | `inputs/AMIGO/TEMPLATE_CUSTOM.xml`, `TEMPLATE_CONSTRAINTS_EXAMPLE.xml`, `TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml` |
| MATLAB problems | `matlabPE`, `matlabNLP`, `matlabMINLP` | `inputs/AMIGO/TEMPLATE_MATLAB_*.xml` |

Every shipped XML input has its JSON twin next to it, same basename
(`inputs/AMIGO/TEMPLATE_B2_SACESS.json`); `inputs/json/` holds five named
examples (`AMIGO.json`, `PLANG.json`, `VEP.json`, `BBOB.json`,
`BBOBnoiseless.json`; `PLANG.json` and the PLANG campaign inputs are not in the
public snapshot), the campaign set is in `inputs/campaign/` and
`inputs/campaign_json/`. Every field is documented in
`doc/manual/DOCUMENTATION_SACESS_SOFTWARE.pdf`, and
`bin/paralleltestbed_CORE --dump-config <input>` prints what the parser
understood of a file before you spend a job on it.

## On the queue

    #!/bin/bash
    #SBATCH -J b2_sacess
    #SBATCH -t 01:00:00
    #SBATCH -n 10
    #SBATCH --mem-per-cpu=3G
    #SBATCH -o logs/%x_%j.out
    #SBATCH -e logs/%x_%j.err
    cd "$SLURM_SUBMIT_DIR"
    source env_vars_export.sh
    mkdir -p output/b2_01
    srun bin/paralleltestbed_CORE inputs/AMIGO/TEMPLATE_B2_SACESS.xml output/b2_01

Submit it from the repository root with `mkdir -p logs` done first: Slurm
creates the log file, not its directory, and a job whose `-o` directory is
missing dies without a word. `-n` is the number of ranks and `srun` replaces
`mpirun`. `scripts/campaign_array.sh` and `scripts/campaign_json_array.sh`
are array-job versions of this for the B2/B4/B5/B6 and PLANG campaigns
(`campaign_json_array.sh`'s PLANG tasks print a SKIP line where the PLANG
inputs are absent); the
`validation/job_*.sh` scripts are the queue layers of the test suite.

New campaigns derive each run's input from a JSON twin with
`tools/derive_input.py` -- the settings by name, checked against the grammar --
instead of editing an XML template with sed; see "Building run inputs for a
campaign" in [docs/json_input.md](docs/json_input.md). The 2026-09 drivers keep
their sed lines for the campaigns they ran.

## Where the results go

Inside the output directory, according to the three switches described under
"Output formats": the per-rank CSVs, `.m` plot scripts and `logfile_id<N>`
with `<detail_output> 1`, one `results.h5` with `<hdf5_output> 1`, one
`results.json` with `<json_output> 1`. `output/` and `logs/` are ignored by
git; evidence worth keeping goes outside the checkout.

For how the methods themselves work, see the manual:
`doc/manual/DOCUMENTATION_SACESS_SOFTWARE.pdf`.

# Licence

lib_hpcopt is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version (SPDX: `GPL-3.0-or-later`). It is distributed in the hope that it will
be useful, but WITHOUT ANY WARRANTY; see `LICENSE` for the full text.

It descends from saCeSS:
Copyright 2015 David R. Penas, Patricia Gonzalez, Jose A. Egea, Ramon Doallo,
Julio R. Banga. The saCeSS manual (`doc/manual/DOCUMENTATION_SACESS_SOFTWARE.pdf`)
is under CC BY-SA 3.0, as its section 12 states.

Third-party components keep their own copyright and licences; they are listed
in `THIRD_PARTY_NOTICES.md`, with the texts their licences ask to keep in
`third_party_licenses/`. Every build links GSL (GPL) and MISQP, which you
supply yourself and which the build requires; HSL, also yours, is needed only
inside the parPE tree. Because the GPL and those licences cannot be met
together, no binary built from this tree, and nothing linked with HSL, may be
distributed.
