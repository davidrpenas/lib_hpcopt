# Third-party notices

lib_hpcopt as a whole is distributed under the GNU General Public License,
version 3 or (at your option) any later version (see `LICENSE` and the
"Licence" section of `README.md`). It contains, or is built against, the
third-party components listed below. Each keeps its own copyright and licence;
nothing here changes them. Where a licence asks for its notice to travel with
the source, the notice is either in the component's own files (named below)
or reproduced in `third_party_licenses/`.

Paths are relative to the repository root. `BPD` stands for
`benchmarks/systemsBiology/biopredynbench-main/source`, `LCC` for
`benchmarks/systemsBiology/lib_cell_cycle_petab/source`, and `B6` for
`BPD/benchmarks/systemsBiology/BioPredyn/B6`.

## Libraries the build compiles or links

### GNU Scientific Library (GSL)

- Where: headers of GSL 1.14 under `lib/gsl-1.14/`, `BPD/lib/gsl-1.14/`,
  `LCC/lib/gsl-1.14/` and `B6/lib64/gsl-1.14/`; a GSL 1.13 installation
  (headers and documentation) under `B6/lib32/gsl-1.13/`. The compiled
  libraries are not in the repository; build GSL yourself (README.md,
  "External dependencies").
- Copyright: the GSL authors (Free Software Foundation, Inc. and others).
- Licence: GNU General Public License, version 3 or later. The full text is
  `LICENSE` at the root, and also
  `B6/lib32/gsl-1.13/share/doc/gsl-1.13/COPYING`.
- The main binary links GSL. This is the main reason the project as a whole
  is GPL-3.0-or-later.
- The random-number generator the methods use is GSL's MT19937 (Mersenne
  Twister, M. Matsumoto and T. Nishimura), through `gsl_rng_mt19937`. The
  repository carries no separate Mersenne Twister source.

### HDF5 1.8.12

- Where: headers under `BPD/lib/hdf5-1.8.12/` and `LCC/lib/hdf5-1.8.12/`.
  The compiled library and the gfortran module files are not in the
  repository.
- Copyright: The HDF Group, and the Board of Trustees of the University of
  Illinois (NCSA HDF5).
- Licence: the HDF5 BSD-style licence. Its text is in
  `third_party_licenses/HDF5-COPYING.txt`. That copy comes from a later HDF5
  release, so its notice years differ from those of 1.8.12; the terms are the
  same.

### SUNDIALS (CVODES and support modules)

- Where: the CVODES sources and headers that libAMIGO builds,
  `BPD/lib/libAMIGO/src/src_cvodes/` and
  `BPD/lib/libAMIGO/include/include_cvodes/`, and SUNDIALS 2.5.0 headers
  under `B6/lib32/sundials-2.5.0/` and `B6/lib64/sundials-2.5.0/` (CVODE and
  CVODES, and also IDA, IDAS and KINSOL, under the same licence).
- Copyright: The Regents of the University of California, produced at the
  Lawrence Livermore National Laboratory; the file headers carry years from
  2002 to 2006.
- Licence: the BSD-style (BSD-3-Clause with LLNL's "Additional BSD Notice")
  licence of SUNDIALS 2.x, which the file headers point to as "the LICENSE
  file". Its text is in `third_party_licenses/SUNDIALS-LICENSE.txt`. That copy
  is the LICENSE of SUNDIALS 2.7.0 (the LLNL/sundials repository, tag
  v2.7.0, the oldest release there), so its copyright line names Lawrence
  Livermore National Security and the years 2002-2016, where the 2.5.0-era
  files name The Regents of the University of California; the conditions and
  the disclaimer are the same.

### libxml2 2.9.1

- Where: headers under `lib/libxml2/`, `BPD/lib/libxml2/` and
  `LCC/lib/libxml2/`.
- Copyright: Daniel Veillard and the libxml2 contributors.
- Licence: MIT. The text is in `third_party_licenses/libxml2-Copyright.txt`.

### NLopt

- Where: headers and package files under `lib/nlopt/`.
- Copyright: Massachusetts Institute of Technology, Steven G. Johnson and the
  authors of the algorithms NLopt bundles.
- Licence: MIT for the parts the headers cover; the notice is at the top of
  `lib/nlopt/include/nlopt.h`. Some algorithms inside the NLopt library
  carry their own licences, which come with the NLopt sources you build
  against.

### Reference BLAS

- Where: `lib/BLAS/`, `BPD/lib/BLAS/` and `LCC/lib/BLAS/` (the reference
  BLAS Fortran routines from netlib).
- Copyright and licence: the reference BLAS is freely available
  software from netlib. Its authors ask that it be credited as "the reference
  BLAS from netlib.org" when it is used or redistributed.

### NL2SOL and the PORT library routines

- Where: `src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol/`, and
  an older copy under `LCC/src/method_module_fortran/eSS/localsolvers/nl2sol/`.
- Origin: the publicly available subset of the PORT3 library from netlib
  (Bell Laboratories; D. M. Gay, L. Kaufman, E. Grosse and others). It
  includes NL2SOL (ACM TOMS Algorithm 573) and its successors.
- Terms: `src_nl2sol/readme` says that the contents of the PORT3 library are
  available by licence, but that the routines it lists -- a set of utility
  routines, NL2SOL and its variants, and SMSNO/SUMSL/HUMSL -- are publicly
  available; those are what is built here. `src_nl2sol/permission` records
  the authors' agreement (nls, dmg, lck, ehg) "that this subset is already
  public domain". Every routine kept here is in that public subset: each kept
  `.f` file is listed as `port/<name>.f` in the netlib index shipped beside
  it, and none of the routines `changes` flags as proprietary is present.
  Two files that came with the sources but are not in that listing,
  `q7rgs.f` and `dq7rgs.f` (never compiled), are not included. The non-commercial
  limited-use agreement and the separate commercial agreement the readme
  mentions concern the entire PORT library, which is not included. The PORT3
  example and checkout programs that came with the sources (`ex/`, `chk/`),
  which call routines outside the public set, are not included either.

### fides (fidesc, the C translation in `src/fidesc/`)

- Where: `src/fidesc/` (all files but `brentq.c`, `zeros.h`,
  `LICENSE.scipy.txt` and `MANIFEST.scipy`) and the fixture
  `validation/fidesc_linked_ref.json`. fidesc is the author's C11 translation
  of fides 0.8.2 (<https://github.com/fides-dev/fides>), copied in by
  `tools/vendor_fidesc.sh`; `src/fidesc/VENDORED.md` records the fidesc commit.
- Upstream: fides, a Python trust-region optimizer for box-constrained
  problems, by Fabian Froehlich (with Peter K. Sorger; F. Froehlich and
  P. K. Sorger, "Fides: Reliable trust-region optimization for parameter
  estimation of ordinary differential equation models", PLoS Computational
  Biology 18(7):e1010322, 2022).
- Copyright of fides: (c) 2020-2023, Fabian Froehlich.
- Licence of fides: BSD-3-Clause. fidesc is a derivative work of fides, so
  its source carries fides' copyright notice, conditions and disclaimer: the
  full text is in `third_party_licenses/fides-LICENSE.md`. The translation
  itself is part of lib_hpcopt and is distributed under its licence.
- fidesc vendors two files of SciPy 1.18.1 verbatim, `brentq.c` and
  `zeros.h` (Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy Developers;
  BSD-3-Clause). The licence text is `src/fidesc/LICENSE.scipy.txt`;
  provenance and checksums are in `src/fidesc/MANIFEST.scipy`. Besides
  those two files, `fx_newton` in `src/fidesc/roots.c` is a C port of the
  scalar Newton branch of `scipy.optimize.newton`
  (`scipy/optimize/_zeros_py.py`), and the code of `src/fidesc/` that
  reproduces `scipy.linalg.norm`, the `scipy.optimize.brentq` wrapper and the
  scipy.linalg eigh/svd/lstsq/orth wrappers of `src/fidesc/lapack.c` follows
  SciPy 1.18.1 too; those parts are under the same SciPy
  BSD-3-Clause notice, `src/fidesc/LICENSE.scipy.txt`.
- Parts of fidesc are C translations of NumPy 2.5.4 routines, written so that
  fidesc reproduces fides' floating-point results bit for bit: the pairwise
  summation of `src/fidesc/pyops.h` (`fx_np_pairwise_sum`, after NumPy's
  `DOUBLE_pairwise_sum`), the element-wise loops and reductions of
  `src/fidesc/stepops.c` (after NumPy's `loops_arithm_fp` and
  `loops_minmax` dispatch and reduce logic), the dot products of
  `src/fidesc/blas.c` (after `cblas_matrixproduct` of NumPy's
  `cblasfuncs.c`), the linear-algebra wrappers of `src/fidesc/lapack.c`
  (after `numpy/linalg`, `umath_linalg.cpp` and `_linalg.py`) and
  `numpy.isclose` in `src/fidesc/roots.c`. Copyright (c) 2005-2025, NumPy
  Developers; licence BSD-3-Clause. The notice, conditions and disclaimer
  are in `third_party_licenses/numpy-LICENSE.txt` (the BSD-3-Clause part of
  NumPy 2.5.4's `LICENSE.txt`).
- Comments in `src/fidesc/` cite sections of fidesc's own design and trace
  documents. Those documents
  belong to the fidesc repository, which is not public; the files are kept
  byte for byte as copied, because suite block 1fv checks them against the
  md5 table of `VENDORED.md`.

### OpenBLAS

- Not in the repository: every build links the system's `libopenblas`
  (README.md, "External dependencies"), and fidesc takes its BLAS and LAPACK
  routines from it.
- Copyright: Zhang Xianyi, Wang Qian, Werner Saar and the OpenBLAS
  contributors; it includes code of GotoBLAS2 (The University of Texas at
  Austin) and of the reference LAPACK.
- Licence: BSD-3-Clause; the notice comes with the OpenBLAS you install.

### cJSON

- Where: `src/input_module/cJSON.c` and `include/input/cJSON.h`.
- Copyright: Dave Gamble and cJSON contributors.
- Licence: MIT. The notice is at the top of both files.

### c-cmaes

- Where: `src/method_module_fortran/eSS/localsolvers/c-cmaes/`.
- Copyright: Nikolaus Hansen.
- Licence: Apache License 2.0, or the GNU Lesser General Public License 2.1
  or later, at your choice. See the `LICENSE` file in that directory.

### qsort_mod

- Where: `src/method_module_fortran/eSS/qsort_mod.f90` (and its older copy
  under `LCC/`).
- Origin: a recursive Fortran 95 quicksort by Juli Rew (SCD Consulting,
  UCAR, 2003), made F-conformant by Walt Brainerd and based on the algorithm
  in Cormen et al., "Introduction to Algorithms". It was published as sample
  code. The file states no licence; the authors are credited in its header.

## Benchmark problems

### BioPreDyn-bench (B1-B6)

- Where: `BPD/benchmarks/systemsBiology/BioPredyn/`, the model code and data
  of problems B1-B6, and the inputs under `inputs/AMIGO/`.
- Origin: A. F. Villaverde, D. Henriques, K. Smallbone, S. Bongard,
  J. Schmid, D. Cicin-Sain, A. Crombach, J. Saez-Rodriguez, K. Mauch,
  E. Balsa-Canto, P. Mendes, J. Jaeger and J. R. Banga, "BioPreDyn-bench:
  a suite of benchmark problems for dynamic modelling in systems biology",
  BMC Systems Biology 9:8 (2015), doi:10.1186/s12918-015-0144-4. Please cite
  it when you use these problems.
- Licence: the model code (`amigoRHS_*.c/.h` of B1-B5 and of
  `BPD/benchmarks/systemsBiology/others/` and its copy
  `LCC/benchmarks/systemsBiology/others/`), the data files (`load_C.mat`, the
  B6 data file `dm_hkgn53_wls_5_003`) and B6's driver `B6/ggn.c`/`ggn.h`
  (Damjan Cicin-Sain) carry no licence statement, and BioPreDyn-bench states
  none that we could find. They are redistributed as BioPreDyn-bench
  published them, with the local changes their headers or this repository's
  documentation describe (the CVODES settings in `load_C.mat`, the residuals
  kept in `ggn.c`). The parts with an explicit licence are listed below.
- The libAMIGO kernel and SRES, which `libAMIGObench.so` is built from, are
  **not** in this repository: README.md, "Components not included in the
  public repository", says how to obtain them.

### B6: the gap-gene model of Drosophila (FlySA)

- Where: `B6/fly/` and `B6/util/`.
- Copyright: John Reinitz (1989-2003); Damjan Cicin-Sain, Anton Crombach and
  Yogi Jaeger (2009-2013); and the other authors named in the file headers.
- Licence: GNU General Public License, version 2 or later. The full notice
  is in `B6/util/lsa.c`.
- The simulated-annealing core (`B6/util/sa.h`, used by `B6/util/lsa.c`)
  descends from code by Jimmy Lam (1988), passed on by Dan Greening. Its
  header says so and states no separate licence.
- `B6/fly/solvers.c` is **not** in this repository. Its routines are based on
  "Numerical Recipes in C" (Press, Teukolsky, Vetterling and Flannery), whose
  licence does not allow redistributing the code in source form. README.md
  says how to obtain it.
- `B6/util/random.c` uses dSFMT (M. Saito and M. Matsumoto, Hiroshima
  University, BSD-3-Clause). The dSFMT sources are not included and that file
  is not built.

### NIST StRD nonlinear regression problems

- Where: `benchmarks/nist/`.
- The data sets are those of the NIST Statistical Reference Datasets, a work
  of the U.S. Government and in the public domain. The C++ port was made
  for this project from the MATLAB implementation in MEIGO2 (see below).
  `benchmarks/nist/README.upstream.md` describes its origin.

### BBOB (COCO)

- Where: `benchmarks/bbob/` (older copies under `LCC/bbob/` and
  `LCC/benchmarks/bbob/`).
- Origin: the BBOB noiseless and noisy test functions of the COCO
  benchmarking platform (N. Hansen, A. Auger, S. Finck, R. Ros and
  co-authors, Inria). The vendored files carry no licence header. Current
  COCO releases are distributed under the BSD-3-Clause licence.

### VEP problems

- Where: the scripts `benchmarks/python/P*_ForwardSimulation_*.py` and the
  C bridge `benchmarks/python/python_interface.c`.
- The scripts are the authors' own work, part of lib_hpcopt and under its
  licence.
- The connectome, gain-matrix and simulated data the scripts read are **not**
  in this repository (README.md, "Components not included in the public
  repository").

### PEtab problems

- No PEtab model is included, and neither are the run configurations of the
  PLANG problems nor their parameter boxes (README.md, "Components not
  included in the public repository").
  The parPE glue under `LCC/` and the patch in
  `benchmarks/systemsBiology/lib_cell_cycle_petab/parpe-patches/` are kept.
  The patch carries changed lines of two upstream projects, under their
  licences: parPE (<https://github.com/ICB-DCM/parPE>, commit `b9fa63e4`;
  MIT licence, Copyright (c) 2019 Daniel Weindl, Paul Stapor, Leonard
  Schmiester) -- build files and small hunks of its C++ sources -- and the
  AMICI 0.11.28 it pins (<https://github.com/AMICI-dev/AMICI>; BSD-3-Clause)
  -- its CMake and build scripts and `src/edata.cpp`. It does not carry
  parPE's `ThirdParty/toms611` (a GNU LGPL C++ translation of TOMS 611): the
  removal of those two files is a separate step in `parpe-patches/README.md`.

## Examples and translations

- `benchmarks/matlab/matlab{MINLP,NLP,PE}.m` and their copies under `LCC/`
  follow MEIGO toolbox examples (ex3.m, ex5.m; MEIGO, J. A. Egea et al.,
  BMC Bioinformatics 15:136 (2014), GPL-3.0).
- The eLSHADE+ kernel (`src/method_module_fortran/eSS/shade.f90`, and
  `coshade.f90` derived from it) is a Fortran translation of MEIGO2's
  `eLSHADEplus.m`; `validation/elshade/EQUIVALENCE.md` records the
  correspondence.
- `examples/alpha_pinene_PE.m` (and its copy under `LCC/`) is an AMIGO2 input
  template.

## Components you supply yourself

None of these is in the repository, and none may be redistributed with it:

- **MISQP** (O. Exler, T. Lehmann and K. Schittkowski), under `lib/misqp/`:
  licensed separately by its authors. It is **required**: the Makefile links
  `libmisqp.so` into every build and CMake asks for it with
  `find_package(MISQP REQUIRED)`.
- **HSL** linear solvers (MA27/MA57 and others, used by Ipopt inside the
  parPE tree): the HSL licence forbids redistribution.
- **parPE, AMICI, Ipopt, fides**: built by you under
  `benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/`. Each comes with its
  own licence.

A binary linked with MISQP or HSL must not be distributed, because GSL (GPL)
and those licences cannot be satisfied together. Every build of this tree
links MISQP, so no binary built from it may be distributed; distribute the
source. See README.md, "Licence".
