#############################################################################
# lib_hpcopt -- CMake build
#############################################################################
# The GNU Makefile in the root of this tree stays authoritative until the two
# builds are shown to produce the same binary (phase 8, task 8.3).  Until then
# this file is a second, independent description of the same build, and every
# difference from the Makefile is a bug in this file unless cmake/README.md
# writes it down as deliberate.
#
# What this buys over the Makefile: out-of-tree builds (so a gnu-mpi and a
# gnu-seq build can exist at once instead of being kept apart by the .toolchain
# stamp), a correct -j because CMake computes the Fortran module order from the
# sources instead of trusting the order of the SRCFORTRAN list, and no objects
# written next to the sources.
#
# The source lists below are explicit.  A $(wildcard ...) cannot be compared
# against anything, and it has already hidden one mistake in this tree:
# SRCFORTRAN listed outputhdf5.f90, a file that never existed, for years.
# validation/cmake_source_parity.sh diffs the two lists and must find nothing.
#############################################################################

cmake_minimum_required(VERSION 3.20)

project(lib_hpcopt
  VERSION 1.0.0
  DESCRIPTION "Cooperative parallel metaheuristics testbed (C + Fortran + C++ + MPI)"
  LANGUAGES C CXX Fortran)

set(HPCOPT_SOURCE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}")
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# Used by validation/cmake_source_parity.sh as a cross-check on the dumped
# source list, and by editors and clang-tools.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR
    "In-source builds are refused: CMakeCache.txt and CMakeFiles/ would land "
    "next to the Makefile objects and the two builds would start eating each "
    "other. Configure into a directory outside the source tree, e.g. "
    "cmake -S . -B <scratch>/cmake-build-mpi.")
endif()

#############################################################################
# BUILD TYPE
#############################################################################
# The Makefile has no optimisation level at all in CFLAGS/FFLAGS; only the two
# C++ rules carry -O2, hard-coded.  "None" is therefore the build type that
# reproduces it, and it is the default here so that a bare
# `cmake -S . -B <dir> -DCMAKE_TOOLCHAIN_FILE=...` is comparable with `make`.
# Release is the daily driver and adds -O2 -- not the CMake habit of
# -O3 -DNDEBUG: -O3 is a different binary from anything this project has ever
# shipped, and -DNDEBUG would delete the assert()s.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE "None" CACHE STRING
      "Build type: None (Makefile-equivalent, no -O) or Release (-O2)" FORCE)
endif()
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS None Release Debug RelWithDebInfo)

foreach(_lang C CXX Fortran)
  set(CMAKE_${_lang}_FLAGS_NONE    ""    CACHE STRING "${_lang} flags, build type None")
  set(CMAKE_${_lang}_FLAGS_RELEASE "-O2" CACHE STRING "${_lang} flags, build type Release")
  mark_as_advanced(CMAKE_${_lang}_FLAGS_NONE CMAKE_${_lang}_FLAGS_RELEASE)
endforeach()

#############################################################################
# OPTIONS
#############################################################################
set(HPCOPT_BENCH "CORE" CACHE STRING
    "Benchmark family compiled in: CORE or PETAB (-D<value> on every C and Fortran TU)")
set_property(CACHE HPCOPT_BENCH PROPERTY STRINGS CORE PETAB)
if(NOT HPCOPT_BENCH MATCHES "^(CORE|PETAB)$")
  message(FATAL_ERROR "HPCOPT_BENCH must be CORE or PETAB, got: ${HPCOPT_BENCH}")
endif()

# HPCOPT_MPI takes its default from the toolchain file: ON for gnu-mpi, OFF for
# gnu-seq.  Configured without a toolchain file, the default is the Makefile
# default, gnu-mpi.
if(NOT DEFINED HPCOPT_MPI_DEFAULT)
  set(HPCOPT_MPI_DEFAULT ON)
endif()
if(NOT DEFINED HPCOPT_TOOLCHAIN_ID)
  set(HPCOPT_TOOLCHAIN_ID "gnu-mpi")
endif()

option(HPCOPT_MPI "Build the parallel variant: -DMPI2 on the TUs and -lmpi at link"
       ${HPCOPT_MPI_DEFAULT})

# HPCOPT_OPENMP is two different things in the Makefile and one option here, so
# read this before changing it.
#   -fopenmp   is a toolchain flag and is passed by BOTH Makefile toolchains,
#              gnu-seq included, because libfides.a is built with OpenMP and the
#              link dies with "libgomp.so.1: DSO missing from command line"
#              without it.  Sequential there means without MPI, not without
#              libgomp.
#   -DOPENMP   is the project own macro, it gates this library OpenMP branches,
#              and it lives in CPARALLEL/FPARALLEL of the gnu-mpi block only.
#              gnu-seq never defines it.
# So HPCOPT_OPENMP drives -fopenmp, and -DOPENMP is emitted only when the build
# is also an MPI build.  With the default option values each toolchain then gets
# exactly the flags its Makefile block has.
option(HPCOPT_OPENMP "Pass -fopenmp (always needed: libfides.a pulls in GOMP)" ON)

option(HPCOPT_ASAN "Build with AddressSanitizer (C, C++ and Fortran)" OFF)
option(HPCOPT_NIST "Compile the vendored NIST StRD problems into the binary" ON)

set(HPCOPT_PYTHON_ROOT "/opt/cesga/2020/software/Core/python/3.9.9" CACHE PATH
    "Python 3.9 prefix to embed (include/python3.9 and lib/libpython3.9.so)")

#############################################################################
# VENDORED DEPENDENCIES
#############################################################################
find_package(MISQP         REQUIRED)
find_package(VendoredXml2  REQUIRED)
find_package(VendoredGSL   REQUIRED)
find_package(VendoredNLopt REQUIRED)
find_package(HDF5Embedded  REQUIRED)
find_package(Fides         REQUIRED)

set(HPCOPT_PYTHON_INCLUDE_DIR "${HPCOPT_PYTHON_ROOT}/include/python3.9")
set(HPCOPT_PYTHON_LIBRARY_DIR "${HPCOPT_PYTHON_ROOT}/lib")
if(NOT EXISTS "${HPCOPT_PYTHON_INCLUDE_DIR}/Python.h")
  message(FATAL_ERROR
    "HPCOPT_PYTHON_ROOT=${HPCOPT_PYTHON_ROOT} has no include/python3.9/Python.h")
endif()

#############################################################################
# COMMON COMPILE SETTINGS
#############################################################################
# The Makefile $(INC) list, in the same order, minus the entries that come from
# the imported targets (misqp, libxml2, gsl, nlopt) and minus
# include/method_module_fortran for the Fortran targets -- see below.
#
# The system HDF5 1.12.1 is deliberately absent: the Makefile never writes -I
# for it either, its headers arrive through the CPATH the hdf5/1.12.1 module
# exports.  Adding an explicit -I for it here would place it BEFORE the
# per-source -I that output_hdf5.c needs, and that one file would then compile
# against 1.12.1 instead of 1.8.12.
set(HPCOPT_INCLUDE_DIRS
  "${HPCOPT_PYTHON_INCLUDE_DIR}"
  "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/python"
  "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/systemsBiology"
  "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/customized"
  "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/bbob"
  "${CMAKE_CURRENT_SOURCE_DIR}/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/include/input"
  "${CMAKE_CURRENT_SOURCE_DIR}/include/method_module"
  "${CMAKE_CURRENT_SOURCE_DIR}/include/method_module/eSS"
  "${CMAKE_CURRENT_SOURCE_DIR}/include/structure_data"
  "${CMAKE_CURRENT_SOURCE_DIR}/include/output"
  "${CMAKE_CURRENT_SOURCE_DIR}/include/error"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module_fortran/eSS"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module_fortran/eSS/localsolvers"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module_fortran/eSS/localsolvers/dhc"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module_fortran/eSS/localsolvers/misqp"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module_fortran/eSS/localsolvers/nl2sol"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module_fortran/eSS/localsolvers/c-cmaes/src"
  "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/include"
  # Makefile: INC += -I$(NIST_DIR), immediately after -I$(NIST_DIR)/include.
  # This is what lets benchmarks/nist/nist_bench.c and src/setup_benchmarks_HPC.c
  # write #include "nist_bench.h"; the seam header is already covered by the
  # include/ directory on the line above.
  "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist")

# include/method_module_fortran is where the Makefile PARKS the .mod files it
# produces (mv *.mod include/method_module_fortran/ after every .f90 rule).  It
# holds no headers at all -- only stale .mod from whatever the last Makefile
# build was.  CMake writes its own modules into the build tree, so putting this
# directory on the Fortran include path would let a stale .mod satisfy a USE and
# produce a binary whose Fortran interfaces do not match its sources.  It stays
# on the C include path only because the Makefile puts it there, where it is a
# no-op.
set(HPCOPT_C_ONLY_INCLUDE_DIRS
  "${CMAKE_CURRENT_SOURCE_DIR}/include/method_module_fortran")

# Verbatim from the Makefile CFLAGS of the gnu blocks, plus -D$(BENCH).
# -MMD is dropped: it only asks gcc to write .d files, which CMake does not need
# and which would land next to the sources.  It changes no code generation.
set(HPCOPT_C_FLAGS
  -no-pie -std=gnu11 -cpp -DGNU -fcommon -DH5_USE_18_API "-D${HPCOPT_BENCH}")

# Verbatim from the Makefile FFLAGS, plus -DEXPORT, which reaches the Fortran
# compile line through $(LIBS): LIBS is passed to the %.o: %.f90 rule.  No .f90
# in this tree tests the macro today; it is kept because the Makefile passes it
# and this file is meant to be comparable, not tidier.
set(HPCOPT_Fortran_FLAGS -cpp -DGNU -std=legacy -DEXPORT)

if(HPCOPT_MPI)
  list(APPEND HPCOPT_C_FLAGS       -DMPI2)
  list(APPEND HPCOPT_Fortran_FLAGS -DMPI2 -DGNU)
endif()
if(HPCOPT_OPENMP)
  list(APPEND HPCOPT_C_FLAGS       -fopenmp)
  list(APPEND HPCOPT_Fortran_FLAGS -fopenmp)
  if(HPCOPT_MPI)
    list(APPEND HPCOPT_C_FLAGS       -DOPENMP)
    list(APPEND HPCOPT_Fortran_FLAGS -DOPENMP)
  endif()
endif()

# The four flags of the phase-6 ASan campaign, verbatim
# (internal note 2026-09-14-phase6-memory section 1.1, where they were exported
# as CFLAGS/FFLAGS into `make BENCH=CORE TOOLCHAIN=gnu-seq`).  Two differences
# from that build, both deliberate and both measured in task 8.5:
#
#   * the Makefile PREPENDS them (CFLAGS += appends to the environment value, so
#     the sanitizer flags come first on the line); CMake appends them after the
#     target's own options.  With build type None there is no other -O and no
#     other -g on any C or Fortran line, so the two orders give the same
#     compilation.  Under -DCMAKE_BUILD_TYPE=Release the appended -O1 WINS over
#     the type's -O2, which is what an ASan build wants anyway.
#   * the Makefile's two .cpp rules never see CFLAGS, so fides_wrap and the NIST
#     port stayed UNINSTRUMENTED there.  Here they are instrumented, at -O1
#     instead of their usual -O2.  More coverage, not less -- but it does mean
#     an ASan build is not byte-comparable with a Makefile ASan build on those
#     fifteen translation units, and -ffp-contract=off is still on the port so
#     its arithmetic is unchanged.
#
# -fsanitize=address also has to reach the LINK line of every executable that
# links instrumented objects; see the nist_* targets below.
set(HPCOPT_ASAN_FLAGS -fsanitize=address -fno-omit-frame-pointer -g -O1)

#############################################################################
# SOURCES -- C  (Makefile: SRC)
#############################################################################
set(HPCOPT_SRC_C
  benchmarks/python/python_interface.c
  benchmarks/bbob/benchmark_functions_BBOB.c
  benchmarks/bbob/benchmarks.c
  benchmarks/bbob/benchmarksdeclare.c
  benchmarks/bbob/benchmarkshelper.c
  benchmarks/bbob/benchmarksnoisy.c
  benchmarks/bbob/dirOK-linux.c
  benchmarks/bbob/fgeneric.c
  benchmarks/customized/example.c
  benchmarks/customized/example_minlp.c
  src/input_module/input_module.c
  src/input_module/cJSON.c
  src/input_module/json_input.c
  src/output/anytime.c
  src/output/csv_table.c
  src/output/output.c
  src/output/output_files.c
  src/output/output_hdf5.c
  src/output/output_json.c
  src/output/read_a_file_line_by_line.c
  src/structure_data/dynamic_list.c
  src/method_module/benchmark_amigo_dl.c
  src/method_module/benchmark_cellcycle_petab_dl.c
  src/method_module/common_solver_operations.c
  src/method_module/evaluationinterface.c
  src/method_module/localsolvers.c
  src/method_module/ls_budget.c
  src/method_module/ls_gn.c
  src/method_module/misqp_io_guard.c
  src/method_module/sampling_space.c
  src/method_module/shade_np0.c
  src/method_module/init_population.c
  src/method_module/parallel_functions.c
  src/method_module/solversinterface.c
  src/method_module/structure_paralleltestbed.c
  src/method_module/eSS/parallel_functions_cooperative_eSS.c
  src/method_module/eSS/coshade_collective.c
  src/derivcheck_amigo.c
  src/derivcheck_nist.c
  src/derivcheck_petab.c
  src/derivcheck_vep.c
  src/localsolve_nist.c
  src/dump_config.c
  src/main_file.c
  src/setup_benchmarks_HPC.c
  # c-cmaes by Nikolaus Hansen (Apache 2.0 / LGPL 2.1)
  src/method_module_fortran/eSS/localsolvers/c-cmaes/src/cmaes.c
  src/method_module_fortran/eSS/localsolvers/c-cmaes/src/boundary_transformation.c
  # The NIST framework benchmark (task 7.3).  The Makefile picks it up with
  # SRC += $(wildcard $(NIST_DIR)/*.c), so it is C, it is in SRC, and it is
  # linked into CORE unconditionally.  It is named here rather than globbed so
  # that a second .c dropped into that directory cannot join the build
  # unnoticed.  It is NOT gated on HPCOPT_NIST: src/setup_benchmarks_HPC.c
  # calls setup_nist_benchmark/nistfunction with no #ifdef around them, so
  # HPCOPT_NIST=OFF fails to link with or without this file.
  benchmarks/nist/nist_bench.c)

#############################################################################
# SOURCES -- Fortran 90  (Makefile: SRCFORTRAN)
#############################################################################
# The Makefile order is a hand-maintained topological sort of the USE graph and
# it is what breaks under -j.  CMake ignores this order and computes the real
# one from the sources; the list is nevertheless kept in the Makefile order so
# that the two can be read side by side.
set(HPCOPT_SRC_FORTRAN
  src/method_module_fortran/eSS/scattersearchtypes.f90
  src/method_module_fortran/eSS/common_functions.f90
  src/method_module_fortran/eSS/coshade_profiles.f90
  src/method_module_fortran/eSS/coshade_init.f90
  src/method_module_fortran/eSS/funcevalinterface.f90
  src/method_module_fortran/eSS/qsort_mod.f90
  src/method_module_fortran/eSS/localsolvers/dhc/dhc.f90
  src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90
  src/method_module_fortran/eSS/localsolvers/localsolver.f90
  src/method_module_fortran/eSS/scattersearchfunctions.f90
  src/method_module_fortran/eSS/localsolvers/localsolve_one.f90
  src/method_module_fortran/eSS/parallelscattersearchfunctions.f90
  src/method_module_fortran/eSS/coshade_cooperation.f90
  src/method_module_fortran/eSS/scattersearch.f90
  src/method_module_fortran/eSS/cess.f90
  src/method_module_fortran/eSS/sacess.f90
  src/method_module_fortran/eSS/hyper.f90
  src/method_module_fortran/eSS/sacde.f90
  src/method_module_fortran/eSS/acessdist.f90
  src/method_module_fortran/eSS/essm.f90
  src/method_module_fortran/eSS/shade.f90
  src/method_module_fortran/eSS/coshade.f90)

#############################################################################
# SOURCES -- NL2SOL  (src_nl2sol/Makefile: SRC)
#############################################################################
# The explicit list of the sub-Makefile, not a glob: the directory holds some
# forty further .f files (aprnt*.f, c6lcf.f, cddiv.f, deigen.f, dhqr2.f,
# dsmnfb.f, zero.f ...) that the sub-Makefile deliberately leaves out,
# plus a nested src_nl2sol/ directory.  A glob would compile them and several
# define symbols that collide with the ones that are compiled.
set(HPCOPT_NL2SOL_DIR src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol)
set(HPCOPT_SRC_NL2SOL_NAMES
  d1mach.f
  i1mach.f
  r1mach.f
  s1mach.f
  s2mach.f
  s3mach.f
  fdump.f
  iceil.f
  iflr.f
  sdump.f
  stkdmp.f
  u9dmp.f
  a9rntc.f
  a9rntd.f
  a9rnti.f
  a9rntl.f
  a9rntr.f
  frmatd.f
  frmati.f
  frmatr.f
  i10wid.f
  a0xtrp.f
  a7sst.f
  c7vfn.f
  d0xtrp.f
  d7dgb.f
  d7dog.f
  d7dup.f
  d7egr.f
  d7mlp.f
  d7tpr.f
  d7upd.f
  da7sst.f
  dalloc.f
  dc7vfn.f
  dd7dgb.f
  dd7dog.f
  dd7dup.f
  dd7mlp.f
  dd7tpr.f
  dd7upd.f
  df7dhb.f
  df7hes.f
  dg7itb.f
  dg7lit.f
  dg7qsb.f
  dg7qts.f
  dh2rfa.f
  dh2rfg.f
  ditsum.f
  divset.f
  dl7itv.f
  dl7ivm.f
  dl7msb.f
  dl7mst.f
  dl7nvr.f
  dl7sqr.f
  dl7srt.f
  dl7svn.f
  dl7svx.f
  dl7tsq.f
  dl7tvm.f
  dl7upd.f
  dl7vml.f
  dmnf.f
  dmnfb.f
  dmng.f
  dmngb.f
  dmnh.f
  dmnhb.f
  dn2cvp.f
  dn2f.f
  dn2fb.f
  dn2g.f
  dn2gb.f
  dn2lrd.f
  dn2p.f
  dn2pb.f
  dn2rdp.f
  dnsf.f
  dnsfb.f
  dnsg.f
  dnsgb.f
  do7prd.f
  dparck.f
  dq7apl.f
  dq7rad.f
  dq7rfh.f
  dq7rsh.f
  dr7mdc.f
  dr7tvm.f
  drldst.f
  drmnf.f
  drmnfb.f
  drmng.f
  drmngb.f
  drmnh.f
  drmnhb.f
  drn2g.f
  drn2gb.f
  drnsg.f
  drnsgb.f
  ds3grd.f
  ds7bqn.f
  ds7cpr.f
  ds7dmp.f
  ds7grd.f
  ds7ipr.f
  ds7lup.f
  ds7lvm.f
  dsm.f
  dv2axy.f
  dv2nrm.f
  dv7cpy.f
  dv7dfl.f
  dv7ipr.f
  dv7prm.f
  dv7scl.f
  dv7scp.f
  dv7shf.f
  dv7swp.f
  dv7vmp.f
  dw7zbf.f
  dxtrap.f
  e9rint.f
  enter.f
  entsrc.f
  eprint.f
  erroff.f
  f7dhb.f
  f7hes.f
  g7itb.f
  g7lit.f
  g7qsb.f
  g7qts.f
  h2rfa.f
  h2rfg.f
  i0tk00.f
  i0tk01.f
  i7copy.f
  i7do.f
  i7mdcn.f
  i7pnvr.f
  i7shft.f
  i8save.f
  i8tsel.f
  ialloc.f
  istkgt.f
  istkin.f
  istkmd.f
  istkqu.f
  istkrl.f
  istkst.f
  itsum.f
  ivset.f
  l7itv.f
  l7ivm.f
  l7msb.f
  l7mst.f
  l7nvr.f
  l7sqr.f
  l7srt.f
  l7svn.f
  l7svx.f
  l7tsq.f
  l7tvm.f
  l7upd.f
  l7vml.f
  leave.f
  m7seq.f
  m7slo.f
  mnf.f
  mnfb.f
  mng.f
  mngb.f
  mnh.f
  mnhb.f
  movebc.f
  movebd.f
  movebi.f
  movebl.f
  movebr.f
  movefc.f
  movefd.f
  movefi.f
  movefl.f
  movefr.f
  mtstak.f
  n2cvp.f
  n2f.f
  n2fb.f
  n2g.f
  n2gb.f
  n2lrd.f
  n2p.f
  n2pb.f
  n2rdp.f
  n7msrt.f
  nerror.f
  nirall.f
  nsf.f
  nsfb.f
  nsg.f
  nsgb.f
  o7prd.f
  parck.f
  q7apl.f
  q7rad.f
  q7rfh.f
  q7rsh.f
  r7mdc.f
  r7tvm.f
  retsrc.f
  rldst.f
  rmnf.f
  rmnfb.f
  rmng.f
  rmngb.f
  rmnh.f
  rmnhb.f
  rn2g.f
  rn2gb.f
  rnsg.f
  rnsgb.f
  s3grd.f
  s7bqn.f
  s7cpr.f
  s7dmp.f
  s7etr.f
  s7grd.f
  s7ipr.f
  s7lup.f
  s7lvm.f
  s7rtdt.f
  s88fmt.f
  setc.f
  setd.f
  seterr.f
  seti.f
  setl.f
  setr.f
  srecap.f
  stinit.f
  stopx.f
  v2axy.f
  v2nrm.f
  v7cpy.f
  v7dfl.f
  v7ipr.f
  v7prm.f
  v7scl.f
  v7scp.f
  v7shf.f
  v7swp.f
  v7vmp.f
  w7zbf.f
  xtrap.f
  )
set(HPCOPT_SRC_NL2SOL "")
foreach(_f IN LISTS HPCOPT_SRC_NL2SOL_NAMES)
  list(APPEND HPCOPT_SRC_NL2SOL "${HPCOPT_NL2SOL_DIR}/${_f}")
endforeach()

#############################################################################
# SOURCES -- C++  (Makefile: SRCCPP)
#############################################################################
set(HPCOPT_SRC_FIDES_WRAP
  src/method_module/fides_wrap.cpp)

set(HPCOPT_SRC_NIST
  benchmarks/nist/src/nist.cpp
  benchmarks/nist/src/nist_models.cpp
  benchmarks/nist/src/nist_jacobian.cpp
  # The exception-free extern "C" seam.  It lives under src/ and is compiled
  # with EXACTLY the flags of the three port sources: a seam built with
  # different flags from the code it wraps is the kind of difference nobody
  # looks for.
  benchmarks/nist/src/nist_capi.cpp)

#############################################################################
# SOURCES -- fidesc  (Makefile: FIDESC_SRC, part of SRC)
#############################################################################
# The C11 translation of fides 0.8.2, copied in by tools/vendor_fidesc.sh and
# never edited by hand (src/fidesc/VENDORED.md names the fidesc commit).  The
# list must equal the Makefile's FIDESC_SRC (validation/cmake_source_parity.sh),
# which suite block 1fv holds to the script's own list.
set(HPCOPT_SRC_FIDESC
  src/fidesc/blas.c
  src/fidesc/bounds.c
  src/fidesc/clock.c
  src/fidesc/eval.c
  src/fidesc/hessian.c
  src/fidesc/hessinit.c
  src/fidesc/l2spec.c
  src/fidesc/lapack.c
  src/fidesc/loop.c
  src/fidesc/md5.c
  src/fidesc/optimizer.c
  src/fidesc/options.c
  src/fidesc/pyops_export.c
  src/fidesc/roots.c
  src/fidesc/stepops.c
  src/fidesc/steps.c
  src/fidesc/subproblem1d.c
  src/fidesc/subproblem_bounded.c
  src/fidesc/subproblem_nd.c
  src/fidesc/trace.c
  src/fidesc/trust_region.c
  src/fidesc/version.c
  # scipy's brentq, which fidesc vendors verbatim (BSD-3, src/fidesc/LICENSE.scipy.txt)
  src/fidesc/brentq.c)

#############################################################################
# TARGETS
#############################################################################
# One OBJECT library per flag group, because the six groups do not share
# flags: the C group carries -DMPI2/-DCORE, fidesc adds -O3 -DFX_BLAS_LINKED to
# the C group's flags, the .f90 group carries -std=legacy
# and owns a module directory, NL2SOL is compiled with FFLAGS only (the
# sub-Makefile never sees FPARALLEL, so its objects have no -fopenmp and no
# -DMPI2), and the two C++ groups are -O2 regardless of build type because the
# Makefile hard-codes -O2 in both .cpp rules.

# --- C ---------------------------------------------------------------------
add_library(hpcopt_c OBJECT ${HPCOPT_SRC_C})
set_target_properties(hpcopt_c PROPERTIES NO_SYSTEM_FROM_IMPORTED TRUE)
target_include_directories(hpcopt_c PRIVATE
  ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
target_link_libraries(hpcopt_c PRIVATE
  MISQP::misqp Vendored::Xml2 Vendored::GSL Vendored::NLopt)
target_compile_options(hpcopt_c PRIVATE ${HPCOPT_C_FLAGS})
if(HPCOPT_ASAN)
  target_compile_options(hpcopt_c PRIVATE ${HPCOPT_ASAN_FLAGS})
endif()

# The one translation unit that must see HDF5 1.8.12 instead of the system
# 1.12.1 that arrives through CPATH.  A per-source COMPILE_OPTIONS lands after
# the target -I list, but an explicit -I always beats CPATH, so this is enough
# -- and it is what the Makefile output_hdf5.o rule does.  Keep it a
# COMPILE_OPTIONS and not an include directory of the target: on the target it
# would reach all forty C files, and the ones that expect 1.12.1 would silently
# compile against 1.8 headers.
set_source_files_properties(src/output/output_hdf5.c
  TARGET_DIRECTORY hpcopt_c
  PROPERTIES COMPILE_OPTIONS "-I${HDF5EMBEDDED_INCLUDE_DIR}")

# The second per-source exception, and the Makefile has the same one
# (`$(NIST_DIR)/%.o: $(NIST_DIR)/%.c`, a pattern rule whose only job is to add
# this flag; commit 1bd4105).  benchmarks/nist/nist_bench.c is the file that
# turns a Jacobian and a residual vector into 2*J^T*R and is checked against a
# complex-step golden to 1e-12 -- the same reason -ffp-contract=off is on the
# C++ port and on nist_test_bench.  Without it here, the copy of that file
# INSIDE the executable would be the one object compiled with flags nobody had
# measured, while the copy the test compiles had the flag.  Last on the line,
# because a later -ffp-contract wins.
set_source_files_properties(benchmarks/nist/nist_bench.c
  TARGET_DIRECTORY hpcopt_c
  PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")

# --- Fortran 90 ------------------------------------------------------------
add_library(hpcopt_fortran OBJECT ${HPCOPT_SRC_FORTRAN})
set_target_properties(hpcopt_fortran PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/fortran_modules")
target_include_directories(hpcopt_fortran PRIVATE ${HPCOPT_INCLUDE_DIRS})
set_target_properties(hpcopt_fortran PROPERTIES NO_SYSTEM_FROM_IMPORTED TRUE)
target_link_libraries(hpcopt_fortran PRIVATE MISQP::misqp)
target_compile_options(hpcopt_fortran PRIVATE ${HPCOPT_Fortran_FLAGS})
# THE SAME MACROS A SECOND TIME, AS DEFINITIONS.  CMake's Fortran dependency
# scanner evaluates `#ifdef` against the target's COMPILE_DEFINITIONS (it reads
# them back as CMAKE_TARGET_DEFINITIONS_Fortran) and never against its compile
# options -- and every -D in this file is an option, because that is how the
# Makefile writes them and this file is meant to be comparable to it.
#
# That was invisible until coshade_cooperation.f90 (phase 11), the first source
# whose USE of a module built by this same target sits inside `#ifdef MPI2`:
#
#     #ifdef MPI2
#         USE scattersearchfunctions
#         USE parallelscattersearchfunctions, ONLY: calc_percentage
#     #endif
#
# With MPI2 unknown to the scanner the branch is skipped, no edge to
# scattersearchfunctions.mod is written into depend.make, and `cmake --build -j`
# is free to compile coshade_cooperation.f90 first:
#     Fatal Error: Cannot open module file 'scattersearchfunctions.mod'
# The source list already has the providers before the consumer, which is why a
# serial build never showed it and a -j 16 one fails every time.
#
# Declaring the macros again as definitions is what the scan reads.  gfortran is
# handed an identical -D twice and compiles exactly what it compiled before; the
# list is derived from HPCOPT_Fortran_FLAGS rather than retyped so that a macro
# added there cannot go missing here.
set(HPCOPT_Fortran_DEFINES "")
foreach(_fflag IN LISTS HPCOPT_Fortran_FLAGS)
  if(_fflag MATCHES "^-D(.+)$")
    list(APPEND HPCOPT_Fortran_DEFINES "${CMAKE_MATCH_1}")
  endif()
endforeach()
list(REMOVE_DUPLICATES HPCOPT_Fortran_DEFINES)
target_compile_definitions(hpcopt_fortran PRIVATE ${HPCOPT_Fortran_DEFINES})
if(HPCOPT_ASAN)
  target_compile_options(hpcopt_fortran PRIVATE ${HPCOPT_ASAN_FLAGS})
endif()

# --- NL2SOL ----------------------------------------------------------------
add_library(hpcopt_nl2sol OBJECT ${HPCOPT_SRC_NL2SOL})
set_target_properties(hpcopt_nl2sol PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/fortran_modules_nl2sol")
# FFLAGS only, on purpose: cd src_nl2sol && $(MAKE) inherits the exported
# FC and FFLAGS and nothing else.
target_compile_options(hpcopt_nl2sol PRIVATE -cpp -DGNU -std=legacy)
if(HPCOPT_ASAN)
  target_compile_options(hpcopt_nl2sol PRIVATE ${HPCOPT_ASAN_FLAGS})
endif()

# --- C++: fides wrapper ----------------------------------------------------
add_library(hpcopt_fides_wrap OBJECT ${HPCOPT_SRC_FIDES_WRAP})
# -I and not -isystem for the fides, gsl-extern and blaze headers: the Makefile
# passes them with -I, and -isystem would both silence their warnings and move
# them behind every -I on the line.
set_target_properties(hpcopt_fides_wrap PROPERTIES NO_SYSTEM_FROM_IMPORTED TRUE)
target_include_directories(hpcopt_fides_wrap PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/include/method_module")
target_link_libraries(hpcopt_fides_wrap PRIVATE Fides::fides)
target_compile_options(hpcopt_fides_wrap PRIVATE -std=c++17 -O2 -fPIC)
if(HPCOPT_ASAN)
  target_compile_options(hpcopt_fides_wrap PRIVATE ${HPCOPT_ASAN_FLAGS})
endif()

# --- C: the vendored fidesc ------------------------------------------------
# The C group's flags plus the three the Makefile appends to these objects
# through C_FLAGS1: -O3 under every build type (the one C target with an
# optimisation level of its own), -DFX_BLAS_LINKED (BLAS/LAPACK from the link's
# -lopenblas, not from dlopened numpy/scipy copies) and the include directory.
# brentq.c alone also gets -fvisibility=hidden, a per-source option like
# nist_bench.c's -ffp-contract=off: the executable is linked --export-dynamic
# and brentq is fidesc's only global without the fx_/fides_ prefix.  Under
# HPCOPT_ASAN the appended -O1 wins over -O3, as for every other target.  No
# -march anywhere. Suite block 1fv counts zero FMA instructions only in the
# Makefile build's src/fidesc objects; these hpcopt_fidesc objects are checked
# by no block (their flags were compared by hand against compile_commands.json
# on 2026-12-08; a known limitation).
add_library(hpcopt_fidesc OBJECT ${HPCOPT_SRC_FIDESC})
target_include_directories(hpcopt_fidesc PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/src/fidesc")
target_compile_options(hpcopt_fidesc PRIVATE ${HPCOPT_C_FLAGS} -O3 -DFX_BLAS_LINKED)
if(HPCOPT_ASAN)
  target_compile_options(hpcopt_fidesc PRIVATE ${HPCOPT_ASAN_FLAGS})
endif()
set_source_files_properties(src/fidesc/brentq.c
  TARGET_DIRECTORY hpcopt_fidesc
  PROPERTIES COMPILE_OPTIONS "-fvisibility=hidden")

# --- C++: NIST StRD --------------------------------------------------------
# -ffp-contract=off is load-bearing, not cosmetic: without it the compiler may
# fuse a*b+c into a single-rounding FMA, which MATLAB never does, and one ulp of
# difference in a fitted value becomes orders of magnitude of relative
# difference in a residual that nearly cancels.  The port is validated against
# the MATLAB original, so do not remove it and do not add -march=native (or any
# other flag that re-enables contraction) here.  These translation units also
# stay zero-dependency: no FIDES_INC, no project include directories.
if(HPCOPT_NIST)
  add_library(hpcopt_nist OBJECT ${HPCOPT_SRC_NIST})
  target_include_directories(hpcopt_nist PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/include"
    "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/src")
  target_compile_options(hpcopt_nist PRIVATE -std=c++17 -O2 -fPIC -ffp-contract=off)
  if(HPCOPT_ASAN)
    target_compile_options(hpcopt_nist PRIVATE ${HPCOPT_ASAN_FLAGS})
  endif()
endif()

#############################################################################
# EXECUTABLE
#############################################################################
# The Makefile keeps the historical name for the default toolchain so that every
# existing job script still finds it, and suffixes the others.
if(HPCOPT_TOOLCHAIN_ID STREQUAL "gnu-mpi")
  set(HPCOPT_PROG_NAME "paralleltestbed_${HPCOPT_BENCH}")
else()
  set(HPCOPT_PROG_NAME "paralleltestbed_${HPCOPT_BENCH}_${HPCOPT_TOOLCHAIN_ID}")
endif()
# ...plus a suffix while the two build systems coexist.  Both write into the
# same bin/ of the source tree -- that is the point: the Makefile binary and
# the CMake binary have to be comparable side by side without a copy step, and
# every job script and every pinned bin/CORE_* stays exactly where it was.
# bin/ is git-ignored (bin/.gitignore is "*"), so nothing here reaches the
# index.  Phase 9 sets HPCOPT_PROG_SUFFIX to "" and the CMake binary takes over
# the historical name.
set(HPCOPT_PROG_SUFFIX "_cmake" CACHE STRING
    "Suffix appended to the executable name while Makefile and CMake coexist")
set(HPCOPT_PROG_NAME "${HPCOPT_PROG_NAME}${HPCOPT_PROG_SUFFIX}")
set(HPCOPT_BIN_DIR "${CMAKE_CURRENT_SOURCE_DIR}/bin" CACHE PATH
    "Directory the executable is written to")

set(HPCOPT_OBJECTS
  $<TARGET_OBJECTS:hpcopt_nl2sol>
  $<TARGET_OBJECTS:hpcopt_c>
  $<TARGET_OBJECTS:hpcopt_fidesc>
  $<TARGET_OBJECTS:hpcopt_fides_wrap>
  $<TARGET_OBJECTS:hpcopt_fortran>)
if(HPCOPT_NIST)
  list(APPEND HPCOPT_OBJECTS $<TARGET_OBJECTS:hpcopt_nist>)
endif()

add_executable(paralleltestbed ${HPCOPT_OBJECTS})
set_target_properties(paralleltestbed PROPERTIES
  # The Makefile links with $(CC).  Left alone, CMake would pick the C++ or the
  # Fortran driver and change which runtime libraries come in implicitly.
  LINKER_LANGUAGE C
  OUTPUT_NAME "${HPCOPT_PROG_NAME}"
  RUNTIME_OUTPUT_DIRECTORY "${HPCOPT_BIN_DIR}")

target_link_options(paralleltestbed PRIVATE
  # --export-dynamic: libAMIGObench.so is dlopened at run time and resolves its
  # HDF5 1.8 symbols against the executable dynamic table.
  -Wl,--export-dynamic
  -no-pie)
if(HPCOPT_OPENMP)
  target_link_options(paralleltestbed PRIVATE -fopenmp)
endif()
if(HPCOPT_ASAN)
  target_link_options(paralleltestbed PRIVATE -fsanitize=address)
endif()

# --whole-archive around the embedded HDF5 1.8.12, and around nothing else.
# $<LINK_LIBRARY:WHOLE_ARCHIVE,...> (CMake 3.24) is the only spelling the
# link-line generator treats as a unit: two raw -Wl, items and a path between
# them are three independent "flags" to CMake, and it reorders them.  On 3.23
# and older there is no such feature and the raw form is all there is; it works
# today, it is simply not guaranteed to stay in place.
if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.24)
  set(HPCOPT_HDF5_18_LINK "$<LINK_LIBRARY:WHOLE_ARCHIVE,HDF5::Embedded18>")
else()
  set(HPCOPT_HDF5_18_LINK
      "-Wl,--whole-archive;${HDF5EMBEDDED_LIBRARY};-Wl,--no-whole-archive")
endif()

# Order matters and is the order of the Makefile link line:
#   $(MISQP) <objects> $(LIBS) $(CLIBS) $(CPARALLEL) -lm $(LDLIBS) $(FIDES_LIB) -lstdc++
# The objects are already in front: they are sources of the executable.
target_link_libraries(paralleltestbed PRIVATE
  MISQP::misqp                       # $(MISQP), by path, ahead of everything
  Vendored::Xml2                     # -L lib/libxml2/lib -lxml2
  Vendored::GSL                      # -L lib/gsl-1.14/lib -lgsl
  -lsz -lstdc++ -lpthread -lrt -lgfortran -lm -ldl -lz
  Vendored::NLopt                    # -lnlopt
  "${HPCOPT_HDF5_18_LINK}"           # --whole-archive libhdf5.a --no-whole-archive
  # Makefile:63 repeats -lz immediately after --no-whole-archive.  It is kept
  # here for the same reason it is there: libhdf5.a is pulled in whole, so
  # every zlib symbol it references becomes undefined at that point of the
  # line, and the earlier -lz (CLIBS, before the archive) is of no help if the
  # linker was invoked --as-needed.  CMake also appends -lz in its implicit
  # trailer, but that is a property of the C compiler driver, not something
  # this build should depend on.
  -lz
  "-L${HPCOPT_PYTHON_LIBRARY_DIR}" -lpython3.9
  # $(CPARALLEL) sits between $(CLIBS) and $(LDLIBS) on Makefile:467, i.e.
  # -lmpi comes AFTER -lpython3.9 and BEFORE -lopenblas -- not at the end.
  # Appending it after -lstdc++ (as the first draft of this file did) both
  # contradicts "-lstdc++ last" and moves an -l past the libraries that need
  # it.  Verify with: grep -o -- "-l[a-z+]*" <build>/CMakeFiles/paralleltestbed.dir/link.txt
  "$<$<BOOL:${HPCOPT_MPI}>:-lmpi>"
  -lopenblas                         # system OpenBLAS; also serves the GSL cblas calls
  -lstdc++fs
  Fides::fides                       # -L .../fides-cpp/build/src -lfides -lspdlog -lfmt
  -lstdc++)                          # last, as in the Makefile

#############################################################################
# bin/nist_info -- the input generator's oracle  (Makefile: nist-info, :537-545)
#############################################################################
# Not a test and not part of the executable.  tools/gen_nist_inputs.py has to
# write a real <dim>/<lb>/<ub> into every generated NIST input, because the XML
# validator counts lb/ub against dim during the parse -- long before
# setup_nist_benchmark replaces all three from the C API -- and it reads those
# three numbers from this program rather than carrying a copy of them, so the
# shipped inputs cannot drift away from the port.  Block 6 of
# validation/run_all_tests.sh re-runs the generator with --check over it.
#
# THE PATH IS bin/nist_info, WITHOUT THE _cmake SUFFIX the executable carries.
# tools/gen_nist_inputs.py:77 is `NIST_INFO = os.path.join(ROOT, "bin",
# "nist_info")` and it reads it from nowhere else -- no argument, no environment
# variable -- so a suffixed copy would simply not be found and block 6 would
# fall back to driving the Makefile.  The two rules are interchangeable rather
# than competing: same source, same four objects, same flags, and bin/ is
# git-ignored, so this is a build product either build system may write.  The
# tidier fix (an environment variable in the generator) is a source-side change
# and belongs to phase 9; it is recorded in the phase-8 gate.
#
# The source lives under benchmarks/nist/tools/ and not in benchmarks/nist/,
# where the Makefile's `SRC += $(wildcard $(NIST_DIR)/*.c)` would sweep a second
# main() into the executable and break the link.  gcc rather than g++ and
# $(NIST_TEST_CFLAGS) (Makefile:501) -- the flags of test_capi, to the letter:
# it is a C translation unit over the C++ port, which is the whole point of it.
if(HPCOPT_NIST)
  add_executable(nist_info
    "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/tools/nist_info.c"
    $<TARGET_OBJECTS:hpcopt_nist>)
  set_target_properties(nist_info PROPERTIES
    LINKER_LANGUAGE C
    OUTPUT_NAME "nist_info"
    RUNTIME_OUTPUT_DIRECTORY "${HPCOPT_BIN_DIR}")
  target_include_directories(nist_info PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/include")
  target_compile_options(nist_info PRIVATE
    -std=gnu11 -O2 -Wall -Wextra -ffp-contract=off)
  target_link_libraries(nist_info PRIVATE -lstdc++ -lm)
  if(HPCOPT_ASAN)
    target_compile_options(nist_info PRIVATE ${HPCOPT_ASAN_FLAGS})
    target_link_options(nist_info PRIVATE -fsanitize=address)
  endif()
endif()

#############################################################################
# NIST StRD unit tests
#############################################################################
# The vendored port carries its own suite; upstream runs it under ctest and so
# does this build.  These ten executables link the four NIST objects and
# nothing else of lib_hpcopt.  The golden-file paths are baked in at compile
# time exactly as the Makefile bakes them, so the binaries do not depend on the
# working directory they are run from.
include(CTest)
if(HPCOPT_NIST AND BUILD_TESTING)
  set(HPCOPT_NIST_TEST_DIR "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/test")
  set(HPCOPT_NIST_TESTS
    test_smoke test_data test_problem test_golden test_certified
    test_invalid test_jacobian test_jacobian_std test_stationarity)
  foreach(_t IN LISTS HPCOPT_NIST_TESTS)
    add_executable(nist_${_t} "${HPCOPT_NIST_TEST_DIR}/${_t}.cpp"
                   $<TARGET_OBJECTS:hpcopt_nist>)
    set_target_properties(nist_${_t} PROPERTIES
      LINKER_LANGUAGE CXX
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/nist_tests")
    target_include_directories(nist_${_t} PRIVATE
      "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/include"
      "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/src"
      "${HPCOPT_NIST_TEST_DIR}")
    target_compile_options(nist_${_t} PRIVATE -std=c++17 -O2 -fPIC -ffp-contract=off)
    # $<TARGET_OBJECTS:hpcopt_nist> carries -fsanitize=address in an ASan build,
    # so every executable that links those objects needs the flag at LINK time
    # too -- without it the link dies on undefined __asan_report_* and the whole
    # ASan configuration fails to build.  Same for nist_test_capi,
    # nist_test_bench and nist_info below.  (Found building
    # -DHPCOPT_ASAN=ON for task 8.5; the option existed since 8.1 but had only
    # ever been configured, never built.)
    if(HPCOPT_ASAN)
      target_compile_options(nist_${_t} PRIVATE ${HPCOPT_ASAN_FLAGS})
      target_link_options(nist_${_t} PRIVATE -fsanitize=address)
    endif()
    target_compile_definitions(nist_${_t} PRIVATE
      "NIST_GOLDEN_PATH=\"${HPCOPT_NIST_TEST_DIR}/golden/nist_golden.csv\""
      "NIST_JAC_PATH=\"${HPCOPT_NIST_TEST_DIR}/golden/nist_golden_jac.csv\"")
    add_test(NAME nist_${_t} COMMAND nist_${_t})
    # Upstream sets these through set_tests_properties; left unset, the two
    # golden tests cover a subset only.
    set_tests_properties(nist_${_t} PROPERTIES
      LABELS "quick"
      ENVIRONMENT "NIST_GOLDEN_IDS=all;NIST_JAC_IDS=all")
  endforeach()

  # test_capi is the one test that is NOT C++.  It is a C translation unit that
  # has never seen a C++ header, linked against the same objects CORE links, so
  # it exercises the seam the way a benchmark would; a seam only ever compiled
  # by the C++ compiler proves nothing about the thing it exists for.  Hence C
  # flags, C linker language, and -lstdc++ -lm to supply what the C++ objects
  # need.
  add_executable(nist_test_capi "${HPCOPT_NIST_TEST_DIR}/test_capi.c"
                 $<TARGET_OBJECTS:hpcopt_nist>)
  set_target_properties(nist_test_capi PROPERTIES
    LINKER_LANGUAGE C
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/nist_tests")
  target_include_directories(nist_test_capi PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/include")
  target_compile_options(nist_test_capi PRIVATE
    -std=gnu11 -O2 -Wall -Wextra -ffp-contract=off)
  target_link_libraries(nist_test_capi PRIVATE -lstdc++ -lm)
  if(HPCOPT_ASAN)
    target_compile_options(nist_test_capi PRIVATE ${HPCOPT_ASAN_FLAGS})
    target_link_options(nist_test_capi PRIVATE -fsanitize=address)
  endif()
  add_test(NAME nist_test_capi COMMAND nist_test_capi)
  set_tests_properties(nist_test_capi PROPERTIES LABELS "quick")

  # Block 5 of validation/run_all_tests.sh, built here instead of with `make`.
  # It is the framework seam over the port rather than the port itself: the REAL
  # benchmarks/nist/nist_bench.c and the REAL src/method_module/ls_gn.c, linked
  # against the same four NIST objects the executable links, with
  # hpcopt_setup_sampling_space stubbed inside the test so that one seam can be
  # measured without dragging the solver layer in.  It asserts the request-flag matrix,
  # value == sum(R^2) bit-exact, J against the port's complex-step golden in the
  # column-major layout calcj_ reads, g == 2*J^T*R with the same 2 that
  # ls_gn_alpha(GN_SSQ) returns, and the 1e300 sentinel becoming DBL_MAX.
  #
  # Flags are block 5's, not this file's C flags: -std=gnu11 -O2 -Wall -Wextra
  # -ffp-contract=off.  The contraction flag is the load-bearing one -- the same
  # reason it is on hpcopt_nist -- and the two TUs recompiled here get it too,
  # which the executable's own copies do not need because they never touch the
  # port's arithmetic directly.
  add_executable(nist_test_bench
    "${CMAKE_CURRENT_SOURCE_DIR}/validation/test_nist_bench.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/nist/nist_bench.c"
    "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/ls_gn.c"
    $<TARGET_OBJECTS:hpcopt_nist>)
  set_target_properties(nist_test_bench PROPERTIES
    LINKER_LANGUAGE C
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/nist_tests")
  target_include_directories(nist_test_bench PRIVATE
    ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
  target_compile_options(nist_test_bench PRIVATE
    -std=gnu11 -O2 -Wall -Wextra -ffp-contract=off)
  target_compile_definitions(nist_test_bench PRIVATE
    "NIST_JAC_PATH=\"${HPCOPT_NIST_TEST_DIR}/golden/nist_golden_jac.csv\"")
  target_link_libraries(nist_test_bench PRIVATE -lstdc++ -lm)
  if(HPCOPT_ASAN)
    target_compile_options(nist_test_bench PRIVATE ${HPCOPT_ASAN_FLAGS})
    target_link_options(nist_test_bench PRIVATE -fsanitize=address)
  endif()
  add_test(NAME nist_test_bench COMMAND nist_test_bench)
  set_tests_properties(nist_test_bench PROPERTIES LABELS "quick" TIMEOUT 600)
endif()

#############################################################################
# VALIDATION SUITE  (validation/run_all_tests.sh, one ctest case per block)
#############################################################################
# validation/run_all_tests.sh is the login-node gate and it stays the authority.
# Every case below is `run_all_tests.sh --only <id>`, so ctest runs exactly the
# shell text the gate runs -- including the awk extractions that pull
# chargelocaloptions_, fides_final_status, check_stopping_criteria and the eSS
# modules VERBATIM out of the shipped sources before compiling them.  Re-typing
# those extractions here would hand ctest a private copy of the code under test,
# which is the one thing a build system must not do: the copy stays green while
# the shipped source rots.  If a block changes, this file needs no edit.
#
# Each block loads its own modules in its own subshell -- the gate environment
# (python/3.10.8 + gcc/gfortran) for the layers that compile and run, the CORE
# binary's runtime (openmpi, hdf5, env_vars_export.sh, python/3.9.9) for the
# layers that drive the executable -- so ctest needs nothing beyond a login
# shell that has Lmod's `module` function.  The script says so itself and exits
# 2 with a named reason if it does not.
#
# Labels:
#   quick  seconds to ~2 min per case: compilers, --dump-config and short 2-8 rank
#          login-node mpiruns (1ms, 1bt, 1me, 1mh); no ODE model, no SLURM.
#   long   three cases: the AMIGO integrity layer (nine benchmarks through a
#          libAMIGObench.so built from this checkout, handed to the binary with
#          HPCOPT_AMIGO_SO), block 3s (the AMIGO Jacobian against finite
#          differences and the objective's bits at fixed points, no CORE
#          binary), and cmake_h5_compare, the Makefile/CMake equivalence itself
#          -- two 2-rank runs of the full solver that write an HDF5 file.
#          Also 3t (the AMIGO time guard) and 3p (the PEtab v4.0.0 sigma
#          residuals, through a lib_cell_cycle_petab_bench.so built from this
#          checkout's glue by tools/build_petab_so.sh, no CORE binary).
#
# NOT registered, and deliberately:
#   block 1    pytest over validation/tests/unit -- phase-independent, and it is
#              the one block that needs the pytest/h5py user site-packages.
#   block 2    run_validation.py writes a report into validation/results/.
#   blocks 1g..1o, 1q, 1v..1z  the derivative and output layers of phases 1-6;
#              they belong to those phases' gates, not to the build-system one.
#   block 4    `make nist-tests` -- it drives the Makefile.  The ten executables
#              it builds are registered above as nist_* ctest cases instead.
#   block 5    `make benchmarks/nist/src/*.o` -- same reason; nist_test_bench
#              above is the CMake-native equivalent, same sources, same flags.
# Every one of these still runs in a full `bash validation/run_all_tests.sh`.
#
# Block 6 WAS on that list until task 8.5 and no longer is.  It used to call
# `make nist-info` unconditionally; it now builds bin/nist_info only when the
# file is missing or older than the port sources, and the nist_info target above
# has already put a newer one there -- so the case runs the block's real work
# (gen_nist_inputs.py --check, then 56 --dump-config pairs) and never reaches
# the Makefile.
option(HPCOPT_VALIDATION_TESTS
       "Register validation/run_all_tests.sh blocks as ctest cases" ON)

if(BUILD_TESTING AND HPCOPT_VALIDATION_TESTS AND UNIX AND
   EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/validation/run_all_tests.sh")
  set(HPCOPT_SUITE "${CMAKE_CURRENT_SOURCE_DIR}/validation/run_all_tests.sh")
  # The binary the driving blocks are pointed at is THIS build's, not the
  # Makefile's.  $HPCOPT_BIN is read by test_dump_config.sh,
  # test_input_battery.sh, test_json_input.py, test_input_parity.py and
  # test_amigo_integrity.py, each of which falls back to
  # ./bin/paralleltestbed_CORE when it is unset -- so a plain
  # `bash validation/run_all_tests.sh` still measures the Makefile binary and
  # ctest still measures the CMake one, from the same script.
  set(HPCOPT_TEST_BIN "${HPCOPT_BIN_DIR}/${HPCOPT_PROG_NAME}")

  # _needs_bin also decides REQUIRED_FILES: without it a missing executable is a
  # "SKIP: ... not built" line and rc=0, i.e. a green ctest case that ran
  # nothing.  With it, ctest reports NOT RUN and says which file is absent.
  function(hpcopt_add_suite_block _id _label _timeout _needs_bin)
    add_test(NAME suite_${_id}
             COMMAND bash "${HPCOPT_SUITE}" --only ${_id}
             WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
    # 77: every block asked for needs a component this tree does not carry
    # (run_all_tests.sh, skip_component) -- reported as skipped, not passed.
    set_tests_properties(suite_${_id} PROPERTIES
      LABELS "${_label}" TIMEOUT ${_timeout} SKIP_RETURN_CODE 77)
    if(_needs_bin)
      set_tests_properties(suite_${_id} PROPERTIES
        ENVIRONMENT "HPCOPT_BIN=${HPCOPT_TEST_BIN}"
        REQUIRED_FILES "${HPCOPT_TEST_BIN}")
    endif()
  endfunction()

  #                        id   label    timeout  needs the binary
  hpcopt_add_suite_block(   1b  quick     300     OFF)  # ls_budget start mark vs its clock
  hpcopt_add_suite_block(  1ms  quick     300     OFF)  # Open MPI's session directory: node-local, not under TMPDIR
  hpcopt_add_suite_block(  1bt  quick     300     OFF)  # saCeSS/COSHADE: the evaluation-count exchange at np 2-8
  # 1me and 1mh run THIS build's binary under mpirun (they take $HPCOPT_BIN when
  # that links libmpi), so only an MPI build registers them, with the binary required.
  if(HPCOPT_TOOLCHAIN_ID STREQUAL "gnu-mpi")
    hpcopt_add_suite_block(1me  quick     600     ON )  # saCeSS/COSHADE spend <maxevaluation> in total (np 2-4)
    hpcopt_add_suite_block(1mh  quick     600     ON )  # the budget inside an iteration at high dimension, against the anytime ledger (np 4)
  endif()
  hpcopt_add_suite_block(  1na  quick     600     OFF)  # natural coordinates (sampling space, checker)
  hpcopt_add_suite_block(  1at  quick     300     OFF)  # the anytime record (recorder, hook sites)
  hpcopt_add_suite_block(  1np  quick     300     OFF)  # HPCOPT_SHADE_NP0 (parser, setup, ERROR[68])
  hpcopt_add_suite_block(   1c  quick    2400     OFF)  # eSS core, 28 Fortran/C cases
  hpcopt_add_suite_block(   1d  quick     300     OFF)  # output_function.g -> nlc
  hpcopt_add_suite_block(   1e  quick     300     OFF)  # eLSHADE+ vs MATLAB (elshade/compare.py)
  hpcopt_add_suite_block(   1f  quick     300     OFF)  # localoptions%empty boundary
  hpcopt_add_suite_block(  1nl  quick     300     OFF)  # NL2SOL: a failed residual vector / Jacobian is NF = 0
  hpcopt_add_suite_block(  1fs  quick     300     OFF)  # fides: what a search counts, what its callback hands fides
  hpcopt_add_suite_block(  1fl  quick     600     OFF)  # fidesc linked to the system OpenBLAS: fixtures in tolerance
  hpcopt_add_suite_block(  1fc  quick     600     OFF)  # fidesc: callfidesc_ and its callback on the vendored fidesc
  hpcopt_add_suite_block(  1fv  quick     600     ON )  # vendored fidesc: the copy, its flags (zero FMA, both toolchains), one fides_minimize in the binary
  hpcopt_add_suite_block(  1ng  quick     300     OFF)  # nlopt.LBFGS / VAR1: E, the chain rule, the guards
  hpcopt_add_suite_block(  1mq  quick     300     OFF)  # MISQP's own I/O is dropped, not fatal
  hpcopt_add_suite_block(  1zv  quick     600     OFF)  # variables at and below 0 in the natural variant
  hpcopt_add_suite_block(  1cm  quick     300     OFF)  # CMA-ES as a local search: callcmaes_ on a scripted objective
  hpcopt_add_suite_block(  1nd  quick     300     OFF)  # NLopt SBPLX/BOBYQA/PRAXIS through callnlopt_ on a scripted objective
  hpcopt_add_suite_block(  1ny  quick     300     OFF)  # negative and zero costs in the output layer
  hpcopt_add_suite_block(  1cv  quick     300     OFF)  # the convergence CSV is opened once a run
  hpcopt_add_suite_block(   1p  quick     600     ON )  # --dump-config is an instrument
  hpcopt_add_suite_block(   1r  quick     600     ON )  # XML/JSON twin parity
  hpcopt_add_suite_block(   1s  quick     600     ON )  # shared input-parser hardenings
  hpcopt_add_suite_block(   1t  quick     300     OFF)  # JSON schema vs the field table
  hpcopt_add_suite_block(   1u  quick    1800     ON )  # every shipped input, round trip
  hpcopt_add_suite_block(  1uc  quick     300     OFF)  # shipped JSON == what the generators write (--check)
  hpcopt_add_suite_block(  1um  quick     600     ON )  # every field mutated, XML vs JSON (both builds)
  hpcopt_add_suite_block(  1ud  quick     600     ON )  # derive_input vs the campaign drivers' sed lines
  hpcopt_add_suite_block(  1ls  quick     600     ON )  # <log_search>: routes, setup refusals, log-variant runs
  hpcopt_add_suite_block(  1vt  quick     300     ON )  # a <vtr> the initial population already meets: the warning
  hpcopt_add_suite_block(  1la  quick     900     ON )  # <log_search> x the anytime record x HPCOPT_SHADE_NP0, AMIGO B2
  hpcopt_add_suite_block(    6  quick    1800     ON )  # the 56 shipped NIST inputs
  hpcopt_add_suite_block(   6f  quick     600     ON )  # --localsolve-nist: a local search from a NIST start point
  hpcopt_add_suite_block(   6g  quick     600     ON )  # --localsolve-nist: local searches that must not lose ground
  hpcopt_add_suite_block(   6h  quick     900     ON )  # --localsolve-nist: fidesc on the 27 NIST problems, both spaces
  hpcopt_add_suite_block(   6i  quick     900     ON )  # --localsolve-nist: fidesc.gn on the 27 NIST problems, both spaces
  hpcopt_add_suite_block(    3  long     5400     ON )  # AMIGO integrity, 9 benchmarks
  hpcopt_add_suite_block(   3s  long     3600     OFF)  # AMIGO Jacobian vs finite differences; the objective's bits
  hpcopt_add_suite_block(   3t  long     1800     ON )  # AMIGO time guard: a solve in progress at <maxtime> is stopped
  hpcopt_add_suite_block(   3p  long     1800     OFF)  # PEtab v4.0.0 sigma residuals: cost - 0.5||R||^2 constant; the Jacobian pass finishes

  # Block 6 needs a second file: bin/nist_info, which tools/gen_nist_inputs.py
  # reads and which the nist_info target above writes.  REQUIRED_FILES names it
  # so that a ctest run over a build configured with HPCOPT_NIST=OFF reports
  # NOT RUN and says which file is absent, instead of letting the block fall
  # through to `make nist-info` inside a tree another build may be using.
  if(TARGET nist_info)
    set_property(TEST suite_6 APPEND PROPERTY
                 REQUIRED_FILES "${HPCOPT_BIN_DIR}/nist_info")
  endif()

  # elshade/compare.py on its own, against the committed fortran_derived.txt.
  # Block 1e rebuilds print_fortran_values.f90 against the shipped
  # common_functions.f90 and compares THAT, which is the stronger statement and
  # needs gfortran; this case needs neither a compiler nor a module and says
  # whether the committed reference tables still agree with each other.  It is
  # pure stdlib python3 (os, sys), so whatever python3 ctest inherits will do.
  add_test(NAME elshade_compare
           COMMAND python3 elshade/compare.py
           WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/validation")
  set_tests_properties(elshade_compare PROPERTIES LABELS "quick" TIMEOUT 120)

  #########################################################################
  # cmake_h5_compare -- the phase-8 claim itself, as a test
  #########################################################################
  # Task 8.3 proved the two build systems produce the same computation by
  # running both binaries on one seeded single-function input and diffing
  # everything the runs wrote, results.h5 included.  That claim is the reason
  # this file may eventually replace the Makefile, and a claim nobody re-checks
  # decays: this case is it, reduced to one input and run by ctest.
  #
  # It is `long` and not `quick` because it launches two 2-rank MPI runs of the
  # full solver -- about ten seconds of compute, but it runs the whole solver
  # under mpirun and writes an HDF5 file.  cmake_equivalence_run.sh sources
  # validation/ompi_session_dir.sh, as run_all_tests.sh does, so the session
  # directory of those runs is on node-local disk, not under a TMPDIR on Lustre.
  #
  # HPCOPT_REFERENCE_BIN is the OTHER side of the comparison: the Makefile's
  # binary, which this build does not produce and must not build.  The default
  # is the name the Makefile gives it for the default toolchain.  With the
  # gnu-seq toolchain there is no Makefile binary at that path and the case
  # reports NOT RUN, which is honest -- task 8.2 could not build a gnu-seq
  # Makefile binary either.
  #
  # Not registered when HPCOPT_MPI is OFF: the sequential binary cannot run a
  # cooperative method at all (ERROR[32]) and the MPI one cannot run a
  # sequential method (ERROR[31]), so there is no input the two could share.
  set(HPCOPT_REFERENCE_BIN "${HPCOPT_BIN_DIR}/paralleltestbed_${HPCOPT_BENCH}"
      CACHE FILEPATH
      "The Makefile-built binary the cmake_h5_compare test compares against")
  if(HPCOPT_MPI AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/validation/cmake_equivalence_run.sh")
    add_test(NAME cmake_h5_compare
             COMMAND bash
                     "${CMAKE_CURRENT_SOURCE_DIR}/validation/cmake_equivalence_run.sh"
                     "${HPCOPT_REFERENCE_BIN}" "${HPCOPT_TEST_BIN}"
             WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
    set_tests_properties(cmake_h5_compare PROPERTIES
      LABELS "long" TIMEOUT 2400
      REQUIRED_FILES "${HPCOPT_REFERENCE_BIN};${HPCOPT_TEST_BIN}")
  endif()
endif()

#############################################################################
# PHASE-11 UNIT TESTS  (COSHADE, the ones ctest can build itself)
#############################################################################
# These five run inside `run_all_tests.sh --only 1b` and `--only 1c`, which are
# already registered above as suite_1b and suite_1c -- so ctest covered them
# from the day they landed.  They are registered a second time, one case each,
# for the reason the nist_* cases are: a suite block that fails names the block
# and then twenty-odd lines of its own output, while a ctest case names the
# test.  Compiling them here is allowed where re-typing an extraction is not,
# because the compile line is the whole of what the block does for these five:
# the sources are the SHIPPED sources, named once, and a change to any of them
# breaks this build exactly as it breaks the block's.
#
# NOT registered here, deliberately: test_coshade_lineage and
# test_coshade_adapt.  The block builds them by pulling
# coshade_lineage_receive and coshade_adapt_decision VERBATIM out of
# coshade_cooperation.f90 with awk (its MPI half cannot be linked on a login
# node) and the named constants out of the module header with sed.  There is no
# CMake pattern in this file for an extracted .inc test -- test_solver_roulette
# and the other extracted cases are not registered individually either -- and
# writing one would mean re-typing the extraction, which hands ctest a private
# copy of the code under test.  Both still run in suite_1c and in a full
# `bash validation/run_all_tests.sh`.
#
# Flags mirror the block, not this build: -O0 and no -DMPI2/-DGNU/-DEXPORT.
# The Sobol assertions compare doubles at 1e-12 and the Fortran cases are the
# ones -fcheck=bounds is the point of, so the optimisation level and the macro
# set are part of what is being run, not an incidental of the build type.
if(BUILD_TESTING AND UNIX)
  set(HPCOPT_VAL_DIR "${CMAKE_CURRENT_SOURCE_DIR}/validation")
  set(HPCOPT_ESS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module_fortran/eSS")

  # --- C, layer 1b ---------------------------------------------------------
  # test_init_population needs the vendored GSL: init_population.c draws its
  # Sobol points with gsl_qrng and its uniform ones with the gsl_rng the caller
  # passes in.
  if(EXISTS "${HPCOPT_VAL_DIR}/test_init_population.c")
    add_executable(test_init_population
      "${HPCOPT_VAL_DIR}/test_init_population.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/init_population.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/sampling_space.c")
    set_target_properties(test_init_population PROPERTIES
      NO_SYSTEM_FROM_IMPORTED TRUE
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_include_directories(test_init_population PRIVATE
      ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
    target_compile_options(test_init_population PRIVATE -O0)
    target_link_libraries(test_init_population PRIVATE Vendored::GSL -lm)
    add_test(NAME test_init_population COMMAND test_init_population)
    set_tests_properties(test_init_population PROPERTIES LABELS "quick" TIMEOUT 180)
  endif()

  if(EXISTS "${HPCOPT_VAL_DIR}/test_coshade_dispatch.c")
    add_executable(test_coshade_dispatch
      "${HPCOPT_VAL_DIR}/test_coshade_dispatch.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/eSS/coshade_collective.c")
    set_target_properties(test_coshade_dispatch PROPERTIES
      NO_SYSTEM_FROM_IMPORTED TRUE
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_include_directories(test_coshade_dispatch PRIVATE
      ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
    target_compile_options(test_coshade_dispatch PRIVATE -O0)
    target_link_libraries(test_coshade_dispatch PRIVATE -lm)
    add_test(NAME test_coshade_dispatch COMMAND test_coshade_dispatch)
    set_tests_properties(test_coshade_dispatch PROPERTIES LABELS "quick" TIMEOUT 180)
  endif()

  # --- C, block 1na (natural coordinates) ----------------------------------
  # Reads the shipped inputs' boxes from ../inputs, so it runs from validation/,
  # exactly as the suite block does.
  if(EXISTS "${HPCOPT_VAL_DIR}/test_sampling_space.c")
    add_executable(test_sampling_space
      "${HPCOPT_VAL_DIR}/test_sampling_space.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/sampling_space.c")
    set_target_properties(test_sampling_space PROPERTIES
      NO_SYSTEM_FROM_IMPORTED TRUE
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_include_directories(test_sampling_space PRIVATE
      ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
    target_compile_options(test_sampling_space PRIVATE -O0)
    target_link_libraries(test_sampling_space PRIVATE Vendored::GSL -lm)
    add_test(NAME test_sampling_space COMMAND test_sampling_space
             WORKING_DIRECTORY "${HPCOPT_VAL_DIR}")
    set_tests_properties(test_sampling_space PROPERTIES LABELS "quick" TIMEOUT 180)
  endif()

  # HPCOPT_CHECK_BOX (block 1na). Built like the suite builds it: the shipped
  # evaluationinterface.c, ls_budget.c and sampling_space.c, -O0, no -DMPI2.
  if(EXISTS "${HPCOPT_VAL_DIR}/test_box_check.c")
    add_executable(test_box_check
      "${HPCOPT_VAL_DIR}/test_box_check.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/evaluationinterface.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/ls_budget.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/sampling_space.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/output/anytime.c")
    set_target_properties(test_box_check PROPERTIES
      NO_SYSTEM_FROM_IMPORTED TRUE
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_include_directories(test_box_check PRIVATE
      ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
    target_compile_options(test_box_check PRIVATE -O0)
    target_link_libraries(test_box_check PRIVATE Vendored::GSL -lm)
    add_test(NAME test_box_check COMMAND test_box_check WORKING_DIRECTORY "${HPCOPT_VAL_DIR}")
    set_tests_properties(test_box_check PROPERTIES LABELS "quick" TIMEOUT 180)
  endif()

  # Natural coordinates (block 1na): the objective sees the point the search
  # holds. The generator cases need the verbatim extraction of
  # create_init_solutions, which only the suite block does; suite_1na runs them.
  if(EXISTS "${HPCOPT_VAL_DIR}/test_natural_eval.c")
    add_executable(test_natural_eval
      "${HPCOPT_VAL_DIR}/test_natural_eval.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/evaluationinterface.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/ls_budget.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/sampling_space.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/output/anytime.c")
    set_target_properties(test_natural_eval PROPERTIES
      NO_SYSTEM_FROM_IMPORTED TRUE
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_include_directories(test_natural_eval PRIVATE
      ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
    target_compile_options(test_natural_eval PRIVATE -O0)
    target_link_libraries(test_natural_eval PRIVATE Vendored::GSL -lm)
    add_test(NAME test_natural_eval COMMAND test_natural_eval WORKING_DIRECTORY "${HPCOPT_VAL_DIR}")
    set_tests_properties(test_natural_eval PROPERTIES LABELS "quick" TIMEOUT 180)
  endif()

  # <log_search> (block 1na): the two maps of the sampling space, the refusals,
  # the checker in both variants and the two objective entries. Built like the
  # suite builds it, but without the verbatim extraction of chargebounds_ and
  # loadinitpoints_ (-DHPCOPT_TEST_CHARGE), which only the suite block makes.
  if(EXISTS "${HPCOPT_VAL_DIR}/test_log_search.c")
    add_executable(test_log_search
      "${HPCOPT_VAL_DIR}/test_log_search.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/evaluationinterface.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/ls_budget.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/sampling_space.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/output/anytime.c")
    set_target_properties(test_log_search PROPERTIES
      NO_SYSTEM_FROM_IMPORTED TRUE
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_include_directories(test_log_search PRIVATE
      ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
    target_compile_options(test_log_search PRIVATE -O0)
    target_link_libraries(test_log_search PRIVATE Vendored::GSL -lm)
    add_test(NAME test_log_search COMMAND test_log_search WORKING_DIRECTORY "${HPCOPT_VAL_DIR}")
    set_tests_properties(test_log_search PROPERTIES LABELS "quick" TIMEOUT 180)
  endif()

  # The anytime record (block 1at): the recorder on a scripted sequence, and
  # the two evaluation entry points it hooks, built as the suite builds them.
  if(EXISTS "${HPCOPT_VAL_DIR}/test_anytime.c")
    find_package(Threads REQUIRED)
    add_executable(test_anytime
      "${HPCOPT_VAL_DIR}/test_anytime.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/output/anytime.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/evaluationinterface.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/ls_budget.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/sampling_space.c")
    set_target_properties(test_anytime PROPERTIES
      NO_SYSTEM_FROM_IMPORTED TRUE
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_include_directories(test_anytime PRIVATE
      ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
    target_compile_options(test_anytime PRIVATE -O0)
    target_link_libraries(test_anytime PRIVATE Vendored::GSL Threads::Threads -lm)
    add_test(NAME test_anytime
             COMMAND test_anytime "${CMAKE_CURRENT_BINARY_DIR}/validation-tests/anytime_scratch")
    set_tests_properties(test_anytime PROPERTIES LABELS "quick" TIMEOUT 180)
  endif()

  # HPCOPT_SHADE_NP0, experimental (block 1np): the parser and the setup read,
  # ERROR[68] in a child. The shipped shade_np0.c alone.
  if(EXISTS "${HPCOPT_VAL_DIR}/test_shade_np0.c")
    add_executable(test_shade_np0
      "${HPCOPT_VAL_DIR}/test_shade_np0.c"
      "${CMAKE_CURRENT_SOURCE_DIR}/src/method_module/shade_np0.c")
    set_target_properties(test_shade_np0 PROPERTIES
      NO_SYSTEM_FROM_IMPORTED TRUE
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_include_directories(test_shade_np0 PRIVATE
      ${HPCOPT_INCLUDE_DIRS} ${HPCOPT_C_ONLY_INCLUDE_DIRS})
    target_compile_options(test_shade_np0 PRIVATE -O0)
    add_test(NAME test_shade_np0 COMMAND test_shade_np0)
    set_tests_properties(test_shade_np0 PROPERTIES LABELS "quick" TIMEOUT 180)
  endif()

  # --- Fortran, layer 1c ---------------------------------------------------
  # Each case gets its own Fortran_MODULE_DIRECTORY: three targets compile
  # scattersearchtypes.f90 and common_functions.f90 and would otherwise race
  # for the same .mod files, and hpcopt_fortran compiles them a fourth time
  # with -DMPI2.  The TIMEOUT is the block's own 120 s bound plus room to
  # start: these link test_donor_stubs.c, an RNG that returns a constant, and a
  # rejection loop that lost its guard would spin rather than fail.
  function(hpcopt_add_coshade_fortran_test _name)
    if(NOT EXISTS "${HPCOPT_VAL_DIR}/${_name}.f90")
      return()
    endif()
    add_executable(${_name} ${ARGN}
      "${HPCOPT_VAL_DIR}/${_name}.f90"
      "${HPCOPT_VAL_DIR}/test_donor_stubs.c")
    set_target_properties(${_name} PROPERTIES
      LINKER_LANGUAGE Fortran
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests/mod_${_name}"
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/validation-tests")
    target_compile_options(${_name} PRIVATE
      $<$<COMPILE_LANGUAGE:Fortran>:-O0;-fcheck=bounds;-std=legacy;-cpp>
      $<$<COMPILE_LANGUAGE:C>:-O0>)
    add_test(NAME ${_name} COMMAND ${_name})
    set_tests_properties(${_name} PROPERTIES LABELS "quick" TIMEOUT 180)
  endfunction()

  hpcopt_add_coshade_fortran_test(test_bound_rules
    "${HPCOPT_ESS_DIR}/scattersearchtypes.f90"
    "${HPCOPT_ESS_DIR}/common_functions.f90")
  hpcopt_add_coshade_fortran_test(test_local_solver_pair
    "${HPCOPT_ESS_DIR}/scattersearchtypes.f90"
    "${HPCOPT_ESS_DIR}/common_functions.f90")
  hpcopt_add_coshade_fortran_test(test_coshade_profiles
    "${HPCOPT_ESS_DIR}/scattersearchtypes.f90"
    "${HPCOPT_ESS_DIR}/common_functions.f90"
    "${HPCOPT_ESS_DIR}/coshade_profiles.f90")
  hpcopt_add_coshade_fortran_test(test_coshade_np0
    "${HPCOPT_ESS_DIR}/scattersearchtypes.f90"
    "${HPCOPT_ESS_DIR}/common_functions.f90"
    "${HPCOPT_ESS_DIR}/coshade_profiles.f90"
    "${HPCOPT_ESS_DIR}/coshade_init.f90")
endif()

#############################################################################
# SOURCE-LIST DUMP  (consumed by validation/cmake_source_parity.sh)
#############################################################################
# Read back from the targets rather than from the variables above, so that the
# dump cannot drift from what is actually compiled.  Only the targets that make
# up the executable are dumped: the NIST test executables are not part of the
# Makefile SRC/SRCCPP/SRCFORTRAN lists and are excluded on both sides of the
# comparison.
set(_hpcopt_dump "")
foreach(_tgt hpcopt_c hpcopt_fidesc hpcopt_fortran hpcopt_nl2sol hpcopt_fides_wrap hpcopt_nist)
  if(TARGET ${_tgt})
    get_target_property(_srcs ${_tgt} SOURCES)
    get_target_property(_sdir ${_tgt} SOURCE_DIR)
    foreach(_s IN LISTS _srcs)
      if(NOT IS_ABSOLUTE "${_s}")
        set(_s "${_sdir}/${_s}")
      endif()
      file(RELATIVE_PATH _rel "${CMAKE_CURRENT_SOURCE_DIR}" "${_s}")
      list(APPEND _hpcopt_dump "${_rel}")
    endforeach()
  endif()
endforeach()
list(SORT _hpcopt_dump)
string(REPLACE ";" "\n" _hpcopt_dump_text "${_hpcopt_dump}")
file(WRITE "${CMAKE_BINARY_DIR}/cmake_sources.txt" "${_hpcopt_dump_text}\n")

#############################################################################
# CONFIGURATION SUMMARY
#############################################################################
list(LENGTH HPCOPT_SRC_C       _n_c)
list(LENGTH HPCOPT_SRC_FORTRAN _n_f90)
list(LENGTH HPCOPT_SRC_NL2SOL  _n_nl2sol)
list(LENGTH _hpcopt_dump       _n_all)
message(STATUS "-----------------------------------------------------------")
message(STATUS "lib_hpcopt ${PROJECT_VERSION}")
message(STATUS "  toolchain        : ${HPCOPT_TOOLCHAIN_ID}")
message(STATUS "  build type       : ${CMAKE_BUILD_TYPE}")
message(STATUS "  executable       : bin/${HPCOPT_PROG_NAME}")
message(STATUS "  HPCOPT_BENCH     : ${HPCOPT_BENCH}")
message(STATUS "  HPCOPT_MPI       : ${HPCOPT_MPI}")
message(STATUS "  HPCOPT_OPENMP    : ${HPCOPT_OPENMP}")
message(STATUS "  HPCOPT_ASAN      : ${HPCOPT_ASAN}")
message(STATUS "  HPCOPT_NIST      : ${HPCOPT_NIST}")
message(STATUS "  python root      : ${HPCOPT_PYTHON_ROOT}")
message(STATUS "  C compiler       : ${CMAKE_C_COMPILER}")
message(STATUS "  Fortran compiler : ${CMAKE_Fortran_COMPILER}")
message(STATUS "  C++ compiler     : ${CMAKE_CXX_COMPILER}")
message(STATUS "  sources          : ${_n_c} C, ${_n_f90} f90, ${_n_nl2sol} nl2sol, "
               "${_n_all} dumped to cmake_sources.txt")
message(STATUS "-----------------------------------------------------------")
