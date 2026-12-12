# The CMake build

The GNU `Makefile` in the root of this tree is still the authoritative build.
Task 8.3 has since shown that the two produce the same *computation* --
identical convergence traces, identical detail files, identical `results.h5`,
identical AMIGO integrity output, from one commit at two ranks
(internal note 2026-09-14-phase8-cmake) -- and the `cmake_h5_compare` `ctest`
case below re-checks that claim on demand. Authority still does not move:
**phase 9 decides whether CMake takes over the name**, and until it does, treat
any difference between the two as a bug in the CMake files, not in the Makefile,
and keep campaign binaries coming from `make`.

What the CMake build gives that the Makefile does not:

* **Out-of-tree builds.** The Makefile writes objects next to the sources and
  they carry no marker saying which toolchain produced them, which is why it
  needs the `.toolchain` stamp to refuse a `gnu-seq` build on top of a `gnu-mpi`
  tree. With CMake the two builds are two directories and can exist at once.
* **A correct `-j`.** The Makefile relies on `SRCFORTRAN` being listed in
  dependency order and on a serial build; CMake scans the `USE`/`MODULE` graph
  and orders the Fortran compilations itself.
* **Nothing written into the source tree but `bin/`** -- no `.o`, no `.d`, and
  no `.mod` parked in `include/method_module_fortran/`.  The executable
  (`..._cmake`) and `bin/nist_info` are written to the source tree `bin/` on
  purpose while the two build systems coexist; see *Configure and build*.
  `bin/` is git-ignored, so a configure or a build never changes `git status`,
  and `-DHPCOPT_BIN_DIR=$BUILD/bin` moves even those out.

---

## Environment

```sh
module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl
source env_vars_export.sh
module load cmake/3.25.3          # AFTER sourcing: see the note below
```

Two things about this sequence are not obvious and both bite.

**The MPI you load is not the MPI you get.** `env_vars_export.sh` loads
`openmpi/4.1.1_ft3`, so whatever OpenMPI was loaded before it is swapped out.
After sourcing, `mpicc` is
`/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.1.1_ft3/bin/mpicc` and
the binary links against **OpenMPI 4.1.1** -- which is what the Makefile binary
in `bin/paralleltestbed_CORE` links against too (`readelf -d` shows
`libmpi.so.40` and a RUNPATH into `openmpi/4.1.1_ft3/lib`). The toolchain file
names the compilers `mpicc`/`mpicxx`/`mpif90` without a path, exactly as the
Makefile does, so both builds resolve to the same wrappers through `PATH`. If
you configure without sourcing `env_vars_export.sh`, you will get a different
MPI and a binary that is not comparable with the Makefile one.

**`module load cmake` must come last.** `env_vars_export.sh` loads
`python/3.9.9`, and that module ships a pip-installed `cmake` 3.22.0 in its
`bin/` which shadows the module. Load `cmake/3.25.3` after sourcing, and check
with `cmake --version` before configuring. `cmake_minimum_required` is 3.20;
3.23.1 is also available and also works.

The compilers behind the wrappers are gcc/gfortran **10.1.0** (`gcc/system`).

---

## Configure and build

```sh
BUILD=<scratch>/cmake-build-mpi   # any directory outside the source tree

cmake -S . -B "$BUILD" \
      -DCMAKE_TOOLCHAIN_FILE=cmake/gnu-mpi.cmake \
      -DCMAKE_BUILD_TYPE=Release

cmake --build "$BUILD" -j 16
```

The executable lands in **`bin/paralleltestbed_CORE_cmake` of the source tree**,
next to the Makefile binary `bin/paralleltestbed_CORE`, not in `$BUILD/bin`.
That is deliberate for as long as the two build systems coexist: the pair has to
be comparable side by side without a copy step, and every job script and every
pinned `bin/CORE_*` snapshot stays exactly where it was.  `bin/` is git-ignored
(`bin/.gitignore` is a single `*`), so nothing a build writes there can reach the
index.

Two cache variables control this and are the phase-9 switch:

| variable | default | |
| --- | --- | --- |
| `HPCOPT_PROG_SUFFIX` | `_cmake` | set it to `""` when CMake takes over the historical name |
| `HPCOPT_BIN_DIR` | `<source>/bin` | set it to `${CMAKE_BINARY_DIR}/bin` for a build that writes nothing into the tree |

Build directories must be **outside** the source tree; the configure step
refuses an in-source build.

### Inode hygiene -- do this after every build

`$LUSTRE` is **over its soft inode quota** (`lfs quota -u $USER $LUSTRE`, the
*files* column), and a full build of one toolchain writes about 660 object
files and 36 `.mod`. They are worth nothing once the executable is linked: this
build is out of tree and every comparison, every `ctest` run and every re-read
of the link line works without them.

```sh
find "$BUILD" -name '*.o' -delete
find "$BUILD" -name '*.mod' -delete -o -name '*.mod.stamp' -delete
```

Keep -- and check they survived, the `find` above is deliberately narrow:

| keep | why |
| --- | --- |
| the executable in `bin/` | it is the product |
| `CMakeCache.txt` | re-configuring on top is a second of work instead of a minute |
| `CMakeFiles/paralleltestbed.dir/link.txt` | the link line, which is the thing reviews read |
| `compile_commands.json` | the per-file flags, same reason |
| `cmake_sources.txt` | what `validation/cmake_source_parity.sh` diffs against |
| `build.log` | the warnings, and the proof of what was built |

A configure you do not intend to build leaves about 900 inodes behind; delete
`$BUILD/CMakeFiles/` whole in that case.

The Makefile has no such step and needs one more: it writes its `.o` and `.d`
**next to the sources**, inside the repository, so a `make` costs the same
inodes in a place no `find` in a build directory can reach.

The sequential build, the one ScatterSearch and shade need, is the same command
with the other toolchain file:

```sh
cmake -S . -B "<scratch>/cmake-build-seq" \
      -DCMAKE_TOOLCHAIN_FILE=cmake/gnu-seq.cmake \
      -DCMAKE_BUILD_TYPE=Release
```

It produces `bin/paralleltestbed_CORE_gnu-seq_cmake`, the Makefile naming plus
the same suffix.

---

## Fortran modules and `-j`

The Makefile compiles the eighteen `.f90` in the hand-maintained order of
`SRCFORTRAN` and then `mv`s the `.mod` it produced into
`include/method_module_fortran/`.  Two things follow from that, and the CMake
build has neither:

* the order is a *hand* topological sort, so `make -j` can start a file before
  the module it `USE`s exists;
* the parked `.mod` outlive the objects that produced them, so a `.f90` whose
  interface changed can be satisfied by yesterday's `.mod` and the build
  succeeds with a binary whose Fortran interfaces do not match its sources.

CMake scans the `USE`/`MODULE` graph, writes the modules into
`$BUILD/fortran_modules` (and `$BUILD/fortran_modules_nl2sol`), and keeps
`include/method_module_fortran` off the Fortran include path entirely.

Checked, not assumed (task 8.2, `-j 8`, both toolchains, from empty): a dummy
`SUBROUTINE` appended to `src/method_module_fortran/eSS/common_functions.f90`
recompiled that file and **exactly** the fifteen `.f90` that `USE
common_functions` -- and relinked -- while `qsort_mod.f90` and
`scattersearchtypes.f90` (which do not use it) and all 257 NL2SOL objects were
left alone.

---

## Build types

| `CMAKE_BUILD_TYPE` | adds            | use it for                                 |
| ------------------ | --------------- | ------------------------------------------ |
| `None` (default)   | nothing         | comparing against the Makefile (task 8.3)  |
| `Release`          | `-O2`           | everything else                            |

The Makefile has **no** optimisation level in `CFLAGS` or `FFLAGS` -- only the
two C++ rules carry a hard-coded `-O2`, and those stay `-O2` here under every
build type. `None` is therefore the type that reproduces the Makefile, and it is
the default so that a bare `cmake -S . -B <dir>` is comparable rather than
faster.

The one C exception is the vendored fidesc (`hpcopt_fidesc`, `src/fidesc/`):
`-O3` in both builds and under every build type -- see *The vendored fidesc*
below.

`Release` is set to `-O2` and not to the CMake default `-O3 -DNDEBUG`: `-O3`
would be a binary this project has never shipped, and `-DNDEBUG` would delete
the `assert()`s.

---

## Options

| Option | Default | Effect |
| --- | --- | --- |
| `HPCOPT_BENCH` | `CORE` | `CORE` or `PETAB`; becomes `-D<value>` on every C and Fortran translation unit, and names the executable. |
| `HPCOPT_MPI` | `ON` (`gnu-mpi`), `OFF` (`gnu-seq`) | `-DMPI2` on the C and Fortran units and `-lmpi` at link. The default comes from the toolchain file. |
| `HPCOPT_OPENMP` | `ON` | Passes `-fopenmp`. See the note below -- this is not the same switch as `-DOPENMP`. |
| `HPCOPT_ASAN` | `OFF` | Adds `-fsanitize=address -fno-omit-frame-pointer -g -O1` to C, C++ and Fortran, and `-fsanitize=address` at link. See below. |
| `HPCOPT_NIST` | `ON` | Compiles the vendored NIST StRD problems into the binary and builds the eleven NIST `ctest` cases and `bin/nist_info`. **`OFF` does not link today** -- see below. |
| `HPCOPT_PYTHON_ROOT` | `/opt/cesga/2020/software/Core/python/3.9.9` | Prefix of the embedded Python 3.9; must contain `include/python3.9/Python.h`. |

### `HPCOPT_NIST=OFF` does not link -- and the fix is not in this build

`HPCOPT_NIST=OFF` drops the NIST sources and the `ctest` cases and then **fails
to link**, with `undefined reference to setup_nist_benchmark` and
`undefined reference to nistfunction`. That is not a gap in the CMake files:
`src/setup_benchmarks_HPC.c` includes `nist_bench.h` (line 21) and calls
`setup_nist_benchmark` / `nistfunction` at lines 359-360 and 370-371 with **no
`#ifdef` around them**, so the seam is referenced unconditionally by a
translation unit the option does not touch. The Makefile never had the option,
so the source was never written to survive its absence.

The fix is source-side -- an `#ifdef HPCOPT_NIST` (or an equivalent weak
fallback returning "benchmark family not built") around those call sites, plus
the matching `target_compile_definitions` here -- and it is **recorded for the
phase gate, not done in phase 8**: phase 8 may not change a source file, because
the whole point of the phase is that the two build systems compile the same
bytes. Until then treat `HPCOPT_NIST` as `ON`-only; leaving it `ON` is also what
keeps the CMake binary comparable with the Makefile one.

### `HPCOPT_OPENMP` is one option for two Makefile things

In the Makefile, `-fopenmp` and `-DOPENMP` are not the same switch and do not
travel together:

* `-fopenmp` is a **toolchain flag** and both Makefile toolchains pass it,
  `gnu-seq` included. `libfides.a` was built with OpenMP and pulls in GOMP
  symbols; without `-fopenmp` the link dies with `libgomp.so.1: DSO missing from
  command line`. Sequential there means *without MPI*, not *without libgomp*.
* `-DOPENMP` is this **project's own macro**; it gates the library's OpenMP
  branches and lives in `CPARALLEL`/`FPARALLEL` of the `gnu-mpi` block only.

So here `HPCOPT_OPENMP` drives `-fopenmp`, and `-DOPENMP` is emitted only when
the build is also an MPI build. With the default option values each toolchain
gets exactly the flags its Makefile block has. If you ever want `-DOPENMP`
without MPI you are asking for a configuration the Makefile has never built.

### `HPCOPT_ASAN=ON`

```sh
ASAN=<scratch>/cmake-build-seq-asan
cmake -S . -B "$ASAN" -DCMAKE_TOOLCHAIN_FILE=cmake/gnu-seq.cmake \
      -DCMAKE_BUILD_TYPE=None -DHPCOPT_ASAN=ON -DHPCOPT_BIN_DIR="$ASAN/bin"
cmake --build "$ASAN" -j 8
```

`-fsanitize=address -fno-omit-frame-pointer -g -O1` on every C, C++ and Fortran
unit -- the four flags the phase-6 campaign exported as `CFLAGS`/`FFLAGS` into
`make BENCH=CORE TOOLCHAIN=gnu-seq`
(internal note 2026-09-14-phase6-memory) -- plus `-fsanitize=address` on
the link line of the executable **and of every test executable that links
instrumented objects**. That last part was missing until task 8.5: the option
had been configured since 8.1 but never built, and the ten `nist_test_*`
executables link `$<TARGET_OBJECTS:hpcopt_nist>`, so without the flag at link
the whole configuration died on undefined `__asan_report_*`.

`gnu-seq`, not `gnu-mpi`: without `-DMPI2` the two sequential methods
(`ScatterSearch`, `shade`) are the ones the input validator accepts, and one
process means one leak report instead of N racing ones. It is also the toolchain
phase 6 measured, so the two are comparable.

`-DHPCOPT_BIN_DIR=$ASAN/bin` is not optional in practice: without it the
sanitizer executable **and a sanitizer `bin/nist_info`** land in the source
`bin/` next to the production ones, and `bin/nist_info` has no `_cmake` suffix
to tell them apart.

Two differences from a Makefile ASan build, both deliberate:

* The Makefile **prepends** the flags (`CFLAGS +=` appends to the environment
  value, so the sanitizer flags come first on the line); CMake appends them
  after the target's own options. With `CMAKE_BUILD_TYPE=None` there is no other
  `-O` and no other `-g` on any C or Fortran line, so the compilation is the
  same. Under `Release` the appended `-O1` wins over the type's `-O2`, which is
  what an ASan build wants anyway.
* The Makefile's two `.cpp` rules never see `CFLAGS`, so `fides_wrap` and the
  fifteen NIST port units stayed **uninstrumented** there. Here they are
  instrumented, at `-O1` instead of their usual `-O2`. More coverage, not less
  -- and `-ffp-contract=off` is still on the port, so its arithmetic is
  unchanged.

**Running it.** `ulimit -v unlimited` (ASan reserves a ~20 TB shadow mapping; a
virtual-size limit aborts it before `main()`), and a node whose
`/proc/sys/kernel/yama/ptrace_scope` is `0` -- where it is not, LeakSanitizer
cannot stop the world and prints **no** leak report at all, which in a log reads
exactly like a run that leaked nothing. `validation/job_asan_seq.sh` does both,
prints `ptrace_scope` and says out loud when the leak totals are absent rather
than zero; `HPCOPT_ASAN_BIN` points it at a binary outside its own tree:

```sh
HPCOPT_ASAN_TREE=$LUSTRE/lib_hpcopt \
HPCOPT_ASAN_BIN=$ASAN/bin/paralleltestbed_CORE_gnu-seq_cmake \
HPCOPT_ASAN_EVID=<evidence dir> \
sbatch validation/job_asan_seq.sh ss_f1
```

---

## Tests

```sh
module load cesga/2020 cmake/3.25.3          # a clean login shell is enough:
ctest --test-dir "$BUILD" --output-on-failure -L quick   # every case loads its
ctest --test-dir "$BUILD" --output-on-failure -L long    # own modules
```

Sixty-nine cases in two labels (`ctest -N`: 64 quick, 5 long).

`quick` (64 cases, ~8.5 min in total, measured 507.6 s on 2026-12-08) is the gate:

| cases | what |
| --- | --- |
| `nist_test_*` (10) | the vendored port's own suite, with `NIST_GOLDEN_IDS=all` and `NIST_JAC_IDS=all` so the two golden tests cover the whole set, as upstream does |
| `nist_test_bench` | `validation/test_nist_bench.c` -- the framework seam over the port: the real `benchmarks/nist/nist_bench.c` and `src/method_module/ls_gn.c` against the same NIST objects the executable links |
| `suite_1b 1c 1d 1e 1f` | the compile-and-run layers of the login suite (`ls_budget` clock, the eSS core, the constraint vector, eLSHADE+ against MATLAB, the local-options boundary) |
| `suite_1p 1r 1s 1t 1u` | the input layers: `--dump-config`, XML/JSON parity, the shared parser battery, the JSON schema, the shipped-input round trip |
| `suite_6` | the 56 shipped NIST inputs: `tools/gen_nist_inputs.py --check` over `bin/nist_info`, then all 28 XML/JSON twin pairs through `--dump-config` |
| `elshade_compare` | `validation/elshade/compare.py` on the committed tables, standalone |
| `suite_1fv 1fc 1fl` | fidesc: the vendored copy against its recorded commit and the build flags (zero FMA, hidden `brentq`), the adapter callbacks (`test_fidesc_cb.c`), the linked backend against the bit-exact fixtures |
| `suite_6h 6i` | fidesc and fidesc.gn over the 54 NIST searches (both spaces), with the solved-count floors |
| the other `suite_1*`, `suite_6f 6g` and `test_*` cases | the remaining login-suite blocks and standalone unit tests; `bash validation/run_all_tests.sh --list` and `ctest -N -L quick` list them |

`long` (5 cases: `suite_3 3s 3t 3p` and `cmake_h5_compare`; the table covers the two described here, the time of the full label was not re-measured on 2026-12-08):

| case | what |
| --- | --- |
| `suite_3` (~101 s) | the AMIGO integrity layer over nine benchmarks. B1 and B3 are the standing known failures and the block itself passes them to the harness as `--expected-fail`, so the case is green while the PASS/FAIL set is the documented one and red the moment it changes. |
| `cmake_h5_compare` (~14 s) | the phase-8 claim itself: the Makefile binary and this build's binary on one seeded single-function input, everything they wrote diffed. |

### `cmake_h5_compare` -- the equivalence, as a test

`validation/cmake_equivalence_run.sh` runs `bin/paralleltestbed_CORE` and
`bin/paralleltestbed_CORE_cmake` on the same fixture -- BBOB f1, `dim 10`,
`seed 12345`, a 60 000-evaluation budget, an unreachable `vtr`, `verbose 0`,
`finish nlopt.SBPLX` -- at `mpirun --oversubscribe -np 2`, and then compares
every file the runs wrote: the CSVs with column 1 (the wall clock) cut off, the
two verbose logfiles with their timestamps and the exchange with the master
stripped, and `results.h5` through
`validation/cmake_h5_compare.py` (`numpy.array_equal`, no tolerance, 56
datasets and attributes compared and 19 time-bearing ones skipped by name).
Task 8.3 established the method and ran it over three functions; this is the
same run reduced to one input so that it fits in a test.

Four things about it are not free choices:

* **Two ranks, not one.** `src/method_module/solversinterface.c:77-163` refuses
  every cooperative method below two ranks (`exit 39`/`40`) and
  `src/input_module/input_module.c:1475-1550` refuses the two sequential ones in
  an MPI build (`ERROR[31]`). No `(binary, input)` pair in this tree optimises
  anything at one rank in an MPI build. Two is also the largest rank count that
  is line-comparable: rank 0 is the master and rank 1 the only slave, so there
  is no migration to race and the trajectory stays a function of the seed.
* **The budget guard is left armed.** Task 8.3 had to run this with
  `LSBUDGET_GLOBAL=0`, because with the guard armed an evaluation-bounded
  saCeSS run did not terminate. Commit `b1f755f` fixed that and the default is
  now what is measured; the script *unsets* the variable rather than trusting
  the caller, so an inherited `LSBUDGET_GLOBAL=0` cannot quietly turn this back
  into the 8.3 run. The armed run ends in five seconds at
  `TOTAL EVALUATIONS 29999` with `EVALUATIONS SKIPPED BY THE TIME GUARD : 50`;
  the disarmed one ended at 30 451 with none skipped. Both binaries agree on
  either number, which is the point.
* **The exchange with the master is compared like a clock, and the final
  refinement is NLopt.** The worker's conversation with the master is answered
  whenever the other side next tests for a message, so how often a request or
  a solution is repeated before its answer arrives depends on the scheduler:
  byte-identical binaries failed on one adaptation-request line in 6 of 7 runs
  (2026-11-25). At two ranks every adaptation answer is a refusal and every
  echoed solution is the worker's own, so those lines are stripped and the
  Gantt tables compared with their send markers removed (in the script and in
  `cmake_h5_compare.py`); an accepted reception or adaptation is still diffed.
  The one place the exchange reached the computation was the final refinement:
  dhc quits on the stop message, so it made one or two evaluations; NLopt
  polls no message. The script's header has the line numbers and the counts.
* **`HPCOPT_REFERENCE_BIN`** is the other side of the comparison -- the
  Makefile's binary, which this build does not produce and must not build. It
  defaults to `bin/paralleltestbed_<BENCH>`, the name the Makefile gives it for
  the default toolchain. The case is `REQUIRED_FILES`-guarded on both binaries,
  so a tree where the Makefile has not been run reports NOT RUN rather than
  green. It is registered only when `HPCOPT_MPI` is `ON`: there is no input a
  sequential and an MPI binary could share.

### How the `suite_*` cases are driven

Each one is `bash validation/run_all_tests.sh --only <id>`. The suite is the
authority and it is not copied: `--only` cuts the requested block out of the
script's own text with `awk` and `eval`s it, with the same `load_gate_env` /
`load_binary_env` helpers and the same `FAIL` accounting a full run uses. So the
`awk` extractions those blocks perform -- pulling `chargelocaloptions_`,
`fides_final_status` and the eSS modules **verbatim** out of the shipped sources
before compiling them -- keep testing the shipped code and not a copy of it, and
a block cannot be green here and red under `bash validation/run_all_tests.sh`.
`--list` prints the block ids.

The cases that drive the executable get `HPCOPT_BIN` pointed at
`bin/paralleltestbed_CORE_cmake`, i.e. at **this** build. The five scripts that
read it (`test_dump_config.sh`, `test_input_battery.sh`, `test_json_input.py`,
`test_input_parity.py`, `test_amigo_integrity.py`) fall back to
`./bin/paralleltestbed_CORE` when it is unset, so a plain suite run still
measures the Makefile binary. Those cases also carry `REQUIRED_FILES`: without
it a missing executable is a `SKIP: ... not built` line and `rc=0`, i.e. a green
case that ran nothing; with it `ctest` says NOT RUN and names the file.

Blocks **4 and 5** of the suite are deliberately **not** registered: they drive
`make` (`make nist-tests`, `make benchmarks/nist/src/*.o`). Block 4's ten
executables are the `nist_test_*` cases above and block 5's is
`nist_test_bench`, both built natively here with the same sources and the same
flags -- `-ffp-contract=off` included. Everything else the suite covers still
runs only in a full suite run: `ctest` is a subset of
`validation/run_all_tests.sh`, never a replacement for it.

**Block 6** was on that list until task 8.5 and is now `suite_6`. It used to
call `make nist-info` unconditionally; it now builds `bin/nist_info` only when
that file is missing or older than the port sources, and the `nist_info` target
(below) has already put a newer one there, so the case does the block's real
work and never reaches the Makefile. The freshness test the block now applies is
stricter than the Makefile rule it replaces: that one compared `bin/nist_info`
against the three `.o` files, this one against the sources those `.o` are made
of.

### `bin/nist_info`, and why it has no `_cmake` suffix

`tools/gen_nist_inputs.py` has to write a real `<dim>`/`<lb>`/`<ub>` into every
generated NIST input, because the XML validator counts `lb`/`ub` against `dim`
while it parses -- long before `setup_nist_benchmark` replaces all three from
the C API. It reads those numbers from `bin/nist_info` rather than carrying a
copy of them, so the 56 shipped inputs cannot drift away from the port.

The CMake target `nist_info` is the mirror of the Makefile's `nist-info`
(`Makefile:537-545`): `benchmarks/nist/tools/nist_info.c`, the same four NIST
objects the executable links, `gcc` rather than `g++`, and
`$(NIST_TEST_CFLAGS)` -- `-std=gnu11 -O2 -Wall -Wextra -ffp-contract=off`, the
flags of `test_capi`, to the letter.

It is the **one** product of this build that does not take the `_cmake` suffix.
`tools/gen_nist_inputs.py:77` is a hard-coded
`os.path.join(ROOT, "bin", "nist_info")` and takes neither an argument nor an
environment variable, so a suffixed copy would simply not be found. The two
rules are interchangeable rather than competing -- same source, same objects,
same flags, and `bin/` is git-ignored -- and `suite_6` is the proof: it re-runs
the generator with `--check` over whichever `bin/nist_info` is there, and the 56
checked-in files still match byte for byte when the CMake-built one is the
oracle. The tidier fix (teach the generator an environment variable) is a
source-side change and is recorded in the phase-8 gate for phase 9.

`-DHPCOPT_BIN_DIR=$BUILD/bin` moves it, with the executable, out of the source
tree -- which is what an ASan build should do, so that a sanitizer binary and a
sanitizer `nist_info` never land next to the production ones.

Set `-DHPCOPT_VALIDATION_TESTS=OFF` to register the NIST cases only.

### Source parity

The one check this build ships for itself:

```sh
validation/cmake_source_parity.sh "$BUILD"
```

It expands `SRC`, `SRCCPP`, `SRCFORTRAN` out of the Makefile with `make --eval`
and `-n` (a dry run -- it never builds and never modifies the Makefile), adds the
explicit list of `src_nl2sol/Makefile`, and diffs the result against the source
list CMake dumps at configure time into `$BUILD/cmake_sources.txt`. The diff must
be empty. Run it after any change to either build description -- the Makefile
collects most of its C with `$(wildcard ...)`, so a new file joins the Makefile
build the moment it is written and joins this one only when it is listed here.

### The vendored fidesc

`src/fidesc/` is fidesc, the C11 translation of fides 0.8.2, copied in by
`tools/vendor_fidesc.sh` and never edited by hand; `src/fidesc/VENDORED.md`
names the fidesc commit and holds an md5 per file. It is the OBJECT library
`hpcopt_fidesc`, compiled with `HPCOPT_C_FLAGS` plus `-O3 -DFX_BLAS_LINKED`
under every build type, as the Makefile compiles `FIDESC_SRC`.
`-DFX_BLAS_LINKED` makes fidesc resolve BLAS/LAPACK from the `-lopenblas` of
the link instead of dlopening numpy/scipy copies. `src/fidesc/brentq.c` alone
also gets `-fvisibility=hidden`, a per-source `COMPILE_OPTIONS` like
`nist_bench.c`'s `-ffp-contract=off`: the executable is linked
`--export-dynamic`, and `brentq` is fidesc's only global symbol without the
`fx_`/`fides_` prefix. Under `-DHPCOPT_ASAN=ON` the appended `-O1` wins over
`-O3`, as for every other target. The intel toolchains are not supported for
fidesc; the Makefile stops on them with an error.

`HPCOPT_SRC_FIDESC` must list exactly the Makefile's `FIDESC_SRC` (this
section's parity check), and suite block 1fv -- ctest case `suite_1fv` --
holds that list to the vendor script's. Block 1fv's flag, zero-FMA and
`brentq` visibility checks read the Makefile build's compile lines and objects
only; no block checks the `hpcopt_fidesc` objects of this build (a known
limitation). After re-vendoring, this build
recompiles what changed by itself (it tracks header dependencies); the Makefile
needs a `make clean`.

---

## Imported libraries

Each vendored dependency has a find module in this directory. They exist so that
a missing library fails at configure time with its own name in the message,
instead of at link time as an undefined symbol.

| Module | Target | Path (relative to the source tree) |
| --- | --- | --- |
| `FindMISQP.cmake` | `MISQP::misqp` | `lib/misqp/gnu/libmisqp.so` |
| `FindVendoredXml2.cmake` | `Vendored::Xml2` | `lib/libxml2/{include,lib}` (libxml2 2.9.1) |
| `FindVendoredGSL.cmake` | `Vendored::GSL` | `lib/gsl-1.14/{include,lib}` (static `libgsl.a`) |
| `FindVendoredNLopt.cmake` | `Vendored::NLopt` | `lib/nlopt/{include,lib64}` |
| `FindHDF5Embedded.cmake` | `HDF5::Embedded18` | `benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12` |
| `FindFides.cmake` | `Fides::fides` | `benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/ThirdParty/fides-cpp` |

`-lsz`, `-lz`, `-lopenblas`, `-lstdc++fs`, `-lspdlog` and `-lfmt` are left as
bare link flags, exactly as the Makefile leaves them, so that the same library
search path resolves them to the same files. `spdlog`/`fmt` must stay the system
pair (spdlog 1.7.0, fmt v7): `libfides.a` was compiled against them, and the
1.10 copy in the Store gives `undefined reference to
fmt::v7::detail::vformat_to`.

### The two HDF5s

There are two HDF5 libraries in this build and confusing them produces a binary
that links and then fails at run time.

* **System HDF5 1.12.1** (module `hdf5/1.12.1`) serves every `.c` that includes
  `<hdf5.h>` except one. Its headers arrive through the `CPATH` the module
  exports; the Makefile never writes a `-I` for it and neither does this build.
  `-DH5_USE_18_API` is defined project-wide so that 1.12 exposes the 1.8
  signatures.
* **Vendored HDF5 1.8.12** is linked as a static archive with
  `-Wl,--whole-archive`, so that every 1.8 symbol lands in the executable's
  dynamic table (together with `-Wl,--export-dynamic`). `libAMIGObench.so` is
  `dlopen`ed at run time and resolves its HDF5 1.8 symbols against the main
  binary. Drop `--whole-archive` and the link still succeeds -- the `dlopen` is
  what breaks.

`src/output/output_hdf5.c` is the one file that must compile against 1.8.12. It
gets the include directory as a **per-source** property:

```cmake
set_source_files_properties(src/output/output_hdf5.c
  TARGET_DIRECTORY hpcopt_c
  PROPERTIES COMPILE_OPTIONS "-I${HDF5EMBEDDED_INCLUDE_DIR}")
```

which reproduces the Makefile's dedicated `output_hdf5.o` rule. An explicit
`-I` beats `CPATH`, so this one file sees 1.8.12 and the other thirty-nine see
1.12.1. This is also why **no `-I` for the system HDF5 may be added to the
target**: a target-level include directory is emitted before the per-source
one, and `output_hdf5.c` would silently compile against the wrong headers.

---

## Known differences from the Makefile

Deliberate, and the list is meant to stay short. Task 8.3 decides whether any of
them has to go.

1. **`-MMD` is dropped** from the C flags. It only asks gcc to write `.d` files,
   which CMake does not need and which would land next to the sources. No effect
   on code generation.
2. **`libmisqp.so` is not linked by a relative path.** The Makefile links it
   through the *relative* path `./lib/misqp/gnu/libmisqp.so`, and because the
   library carries no `SONAME` the linker copies that relative string straight
   into `DT_NEEDED` -- which is why `bin/paralleltestbed_CORE` only runs when the
   working directory is the repository root (`readelf -d` shows
   `NEEDED [./lib/misqp/gnu/libmisqp.so]`). CMake builds out of tree and emits
   `-L<abs>/lib/misqp/gnu -lmisqp` plus an RPATH entry, so the CMake binary runs
   from anywhere.
3. **RPATH.** The Makefile binary has only the RUNPATH `mpicc` gives it
   (hwloc, `openmpi/4.1.1_ft3/lib`) and finds `libxml2`, `libnlopt` and
   `libpython3.9` through `LD_LIBRARY_PATH`. CMake additionally records the
   directories of the shared libraries it links (misqp, libxml2, nlopt), so the
   CMake binary needs less of an environment. Set `CMAKE_SKIP_BUILD_RPATH=ON` if
   you need the Makefile behaviour exactly.
4. **`--whole-archive` is spelled `--push-state,--whole-archive` /
   `--pop-state`.** That is what `$<LINK_LIBRARY:WHOLE_ARCHIVE,...>` emits; it is
   the same thing and it is safer, because it cannot leave `--whole-archive` in
   force for a library further down the line.
5. **`-lmpi` is a link flag only.** The Makefile has it inside `CPARALLEL`,
   which it passes to compile lines as well, where gcc ignores it. Its *place*
   on the link line is the Makefile place and not the end of the line: `$(CPARALLEL)`
   sits between `$(CLIBS)` and `$(LDLIBS)` on `Makefile:467`, so `-lmpi` comes
   after `-lpython3.9` and before `-lopenblas`, and `-lstdc++` stays last.
6. **`bin/nist_info` is written without the `_cmake` suffix**, so the two build
   systems write the same path. `tools/gen_nist_inputs.py:77` hard-codes
   `ROOT/bin/nist_info`; see the `suite_6` section above for why that is safe
   here and what the phase-9 fix is.
7. **An ASan build instruments the C++ units and the Makefile's does not**, and
   it puts `-O1` on them where the Makefile leaves `-O2`. See the
   `HPCOPT_ASAN=ON` section.
8. **Implicit libraries are repeated.** CMake appends the compiler's own
   implicit link set (`-lgfortran -lquadmath -lmpi_mpifh ...`) after the
   explicit list, so several libraries appear twice. Harmless -- but it is not
   relied on: the second `-lz` that `Makefile:63` writes right after
   `--no-whole-archive` is spelled out in `CMakeLists.txt` as well, because
   `libhdf5.a` is pulled in whole and a zlib that only arrives through a
   compiler-driver default is not a dependency this build should have.
