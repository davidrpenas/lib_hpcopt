BUILDDIR=.
LIBRARY=$(BUILDDIR)/lib

BENCH ?= CORE
CFLAGS += -D$(BENCH)
#############################################################################
## TOOLCHAIN SELECTION
#############################################################################
# Which compiler set to build with. Until now this was done by hand: comment
# out the CC/FC/CPARALLEL lines of one block and uncomment another. That is how
# ScatterSearch and shade were meant to be built -- they are sequential methods
# and refuse to start under MPI with ERROR[31] -- and in practice nobody did it,
# so two of the nine methods were unreachable.
#
#   make BENCH=CORE                      parallel, gcc/gfortran + OpenMPI (default)
#   make BENCH=CORE TOOLCHAIN=gnu-seq    sequential gcc/gfortran -> ScatterSearch, shade
#   make BENCH=CORE TOOLCHAIN=intel-mpi  parallel, icc/ifort + IntelMPI
#   make BENCH=CORE TOOLCHAIN=intel-seq  sequential icc/ifort
#
# One Makefile rather than one per toolchain: the source lists and rules below
# are ~200 lines that would otherwise be copied four times and drift apart.
#
# The objects live next to their sources and carry no toolchain marker, so
# switching without cleaning would silently mix objects built with -DMPI2 and
# without. The stamp rule further down refuses to do that.
TOOLCHAIN ?= gnu-mpi

# Checked against a list, not against $(CC): make gives CC a built-in default of
# "cc", so testing it for emptiness never fires.
ifeq ($(filter $(TOOLCHAIN),gnu-mpi gnu-seq intel-mpi intel-seq),)
$(error unknown TOOLCHAIN "$(TOOLCHAIN)": use gnu-mpi, gnu-seq, intel-mpi or intel-seq)
endif

# The objects are written next to their sources and carry nothing that says
# which toolchain produced them, so building gnu-seq on top of a gnu-mpi tree
# would quietly mix objects compiled with -DMPI2 and without -- and the result
# links, which is the worst part. The stamp records the last toolchain and the
# build refuses to continue if it changed.
TCSTAMP := .toolchain
LAST_TOOLCHAIN := $(shell cat $(TCSTAMP) 2>/dev/null)
# Skipped for the clean targets. $(error) fires while the makefile is being
# parsed, so without this exemption a stale stamp blocked "make clean" -- the
# one command that clears it -- and there was no way out but deleting the file
# by hand.
ifeq ($(filter clean cleanobj veryclean,$(MAKECMDGOALS)),)
ifneq ($(LAST_TOOLCHAIN),)
ifneq ($(LAST_TOOLCHAIN),$(TOOLCHAIN))
$(error the objects on disk were built with TOOLCHAIN=$(LAST_TOOLCHAIN); run "make clean" before building $(TOOLCHAIN))
endif
endif
endif

#############################################################################
## gnu-mpi: PARALLEL GCC/GFORTRAN + OPENMPI  (the default)
#############################################################################
ifeq ($(TOOLCHAIN),gnu-mpi)
CC:=mpicc
FC:=mpif90
CPP:=mpic++

CLIBS+=  -lsz -lstdc++ -lpthread -lrt -lgfortran -lm -ldl -lz -lnlopt
# HDF5 1.8.12 embedded in main binary so libAMIGObench.so can find 1.8 API symbols
CLIBS += -Wl,--whole-archive benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/lib/libhdf5.a -Wl,--no-whole-archive -lz
CFLAGS+= -no-pie -std=gnu11 -cpp -DGNU -MMD -fcommon -DH5_USE_18_API 
LDLIBS+= -lopenblas -lstdc++fs
CPARALLEL+= -DMPI2 -lmpi -DOPENMP -fopenmp
FLIBS+=
FFLAGS+= -cpp -DGNU -std=legacy 
FPARALLEL+= -DMPI2 -DGNU -DOPENMP -fopenmp
INC+=  -I$(LIBRARY)/misqp/gnu
LIBS+= -L$(LIBRARY)/misqp/gnu
MISQP=   $(LIBRARY)/misqp/gnu/libmisqp.so

endif

#############################################################################
## gnu-seq: SEQUENTIAL GCC/GFORTRAN -- the one ScatterSearch and shade need
#############################################################################
ifeq ($(TOOLCHAIN),gnu-seq)
CC:= gcc
FC:= gfortran
CPP:= g++
CLIBS+= -lsz -lstdc++ -lpthread -lrt -lgfortran -lm -ldl -lz -lnlopt
CLIBS += -Wl,--whole-archive benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/lib/libhdf5.a -Wl,--no-whole-archive -lz
CFLAGS+= -no-pie -std=gnu11 -cpp -DGNU -MMD -fcommon -DH5_USE_18_API
LDLIBS+= -lopenblas -lstdc++fs
FFLAGS+= -cpp -DGNU -std=legacy
INC+=  -I$(LIBRARY)/misqp/gnu
LIBS+= -L$(LIBRARY)/misqp/gnu
MISQP=   $(LIBRARY)/misqp/gnu/libmisqp.so
# No -DMPI2 and no -DOPENMP: that is the whole point, because with MPI2 defined
# input_module.c exits with ERROR[31] for ScatterSearch and shade.
#
# -fopenmp IS still passed, which is not a contradiction: it is the toolchain
# flag, while -DOPENMP is the project macro that turns on this library own
# OpenMP branches. libfides.a is built with OpenMP and pulls in GOMP symbols, so
# without -fopenmp the link dies with "libgomp.so.1: DSO missing from command
# line". Sequential here means without MPI, not without libgomp.
CPARALLEL+= -fopenmp
FPARALLEL+= -fopenmp
endif

#############################################################################
## intel-mpi / intel-seq: kept as they were, still untested here
#############################################################################
ifeq ($(TOOLCHAIN),intel-mpi)
CC:=   mpiicc
FC:=   mpiifort
AR:=   xiar
LD:=   xild
CLIBS+=  -cxxlib -lrt -lhdf5 -limf -lifcore -lm -lz
CFLAGS+= -O3 -DINTEL -ipo -xHost -MMD
CPARALLEL+= -openmp -pthread -mt_mpi -DOPENMP -DMPI2
FLIBS+=  -cxxlib
FFLAGS+= -O3 -fpp -ipo -xHost -DEXPORT
FPARALLEL+= -openmp -DOPENMP -DMPI2 -DINTEL -mt_mpi
BLAS+= $(LIBRARY)/BLAS/libblas.a
LIBS+= -L$(LIBRARY)/BLAS -lblas
INC+=  -I$(LIBRARY)/misqp/intel
LIBS+= -L$(LIBRARY)/misqp/intel
MISQP=   $(LIBRARY)/misqp/intel/libmisqp.so
endif

ifeq ($(TOOLCHAIN),intel-seq)
CC:=   icc
FC:=   ifort
AR:=   xiar
LD:=   xild
CLIBS+=  -cxxlib -lrt -lhdf5 -lxml2 -limf -lifcore -lm -lz
CFLAGS+= -O3 -ipo -xHost -DINTEL -MMD
FLIBS+=  -cxxlib
FFLAGS+= -O3 -ipo -xHost -fpp -DEXPORT -DINTEL
BLAS+= $(LIBRARY)/BLAS/libblas.a
LIBS+= -L$(LIBRARY)/BLAS -lblas
INC+=  -I$(LIBRARY)/misqp/intel
LIBS+= -L$(LIBRARY)/misqp/intel
MISQP=   $(LIBRARY)/misqp/intel/libmisqp.so
endif

# The vendored fidesc (src/fidesc, see FIDESC_SRC below) is compiled into every
# build and has only been built and measured with the two GNU toolchains. The
# intel flags (-O3 -ipo -xHost, and icc's value-unsafe default fp-model) would
# fuse multiply-adds and change its arithmetic, so the intel toolchains stop
# here rather than build something nobody has checked. The clean targets are
# exempt, as for the toolchain stamp above.
ifneq ($(filter intel-mpi intel-seq,$(TOOLCHAIN)),)
ifeq ($(filter clean cleanobj veryclean,$(MAKECMDGOALS)),)
$(error TOOLCHAIN=$(TOOLCHAIN): the vendored fidesc in src/fidesc is not supported with the intel toolchains; use gnu-mpi or gnu-seq)
endif
endif


#############################################################################
## PYTHON
#############################################################################
PYTHON_INC=/opt/cesga/2020/software/Core/python/3.9.9/include/python3.9
PYTHON_LIB=/opt/cesga/2020/software/Core/python/3.9.9/lib
CLIBS+= -L$(PYTHON_LIB) -lpython3.9
INC+= -I$(PYTHON_INC)
#############################################################################


#############################################################################
## PARALLEL ICC/IFORT - INTELMPI
############################################################################
#CC:=   mpiicc
#FC:=   mpiifort
#AR:=   xiar
#LD:=   xild
#CLIBS+=  -cxxlib -lrt -lhdf5 -limf -lifcore
#CLIBS+=  -lm -lz
#CFLAGS+= -O3 -DINTEL -ipo -xHost -MMD
#CPARALLEL+= -openmp -pthread -mt_mpi -DOPENMP -DMPI2
#FLIBS+=  -cxxlib
#FFLAGS+= -O3 -fpp -ipo -xHost -DEXPORT
#FPARALLEL+= -openmp -DOPENMP -DMPI2 -DINTEL -mt_mpi
#BLAS+= $(LIBRARY)/BLAS/libblas.a
#LIBS+= -L$(LIBRARY)/BLAS -lblas
#INC+=  -I$(LIBRARY)/misqp/intel
#LIBS+= -L$(LIBRARY)/misqp/intel
#MISQP=   $(LIBRARY)/misqp/intel/libmisqp.so
#############################################################################

#############################################################################
## PARALLEL ICC/IFORT - OPENMPI
#############################################################################
#OPENMPI:=/opt/MPI/openmpi-1.10.2/linux/intel_16.0.2.181
#CC:=   mpicc
#FC:=   mpif90
#AR:=   xiar
#LD:=   xild
#CLIBS+=  -cxxlib -lrt -lhdf5 -lxml2 -limf -lifcore
#CLIBS+=  -lm -lz
#CFLAGS+= -O3 -ipo -xHost -DINTEL -MMD
#CPARALLEL+= -openmp -pthread -lmpi -DOPENMP -DMPI2
#FLIBS+=  -cxxlib
#FFLAGS+= -O3 -ipo -xHost -fpp -DEXPORT -DINTEL
#FPARALLEL+= -openmp -DOPENMP -DMPI2 -lmpi
#BLAS+= $(LIBRARY)/BLAS/libblas.a
#LIBS+= -L$(LIBRARY)/BLAS -lblas
#INC+=  -I$(LIBRARY)/misqp/intel
#LIBS+= -L$(LIBRARY)/misqp/intel
#MISQP=   $(LIBRARY)/misqp/intel/libmisqp.so
##############################################################################

#############################################################################
## SEQUENTIAL GCC/GFORTRAN
#############################################################################
#CC:= gcc
#FC:= gfortran
#CLIBS+= -lstdc++ -lpthread -lrt -lgfortran -lm -ldl -lz
#CFLAGS+= -O3 -cpp -DGNU -MMD
#FLIBS+=
#FFLAGS+= -O3 -cpp -DGNU
#LIBS+= -L$(LIBRARY)/BLAS -lblas
#INC+=  -I$(LIBRARY)/misqp/gnu
#LIBS+= -L$(LIBRARY)/misqp/gnu
#MISQP=   $(LIBRARY)/misqp/gnu/libmisqp.so
#############################################################################

#############################################################################
## SEQUENTIAL ICC/IFORT
##############################################################################
#CC:=   icc
#FC:=   ifort
#AR:=   xiar
#LD:=   xild
#CLIBS+=  -cxxlib -lrt -lhdf5 -lxml2 -limf -lifcore -lm -lz
#CFLAGS+= -O3 -ipo -xHost -DINTEL -MMD
#FLIBS+=  -cxxlib
#FFLAGS+= -O3 -ipo -xHost -fpp -DEXPORT -DINTEL
#BLAS+= $(LIBRARY)/BLAS/libblas.a
#LIBS+= -L$(LIBRARY)/BLAS -lblas
#INC+=  -I$(LIBRARY)/misqp/intel
#LIBS+= -L$(LIBRARY)/misqp/intel
#MISQP=   $(LIBRARY)/misqp/intel/libmisqp.so
#############################################################################


#############################################################################
# specific benchmarks
#############################################################################
$(info BENCH=$(BENCH))

#############################################################################
## XML
#############################################################################
INC+= -I$(LIBRARY)/libxml2/include
LIBS+= -L$(LIBRARY)/libxml2/lib -lxml2

#############################################################################
## R (disabled)
#############################################################################
#R_HOME=/usr/lib64/R
#INC+=-I$(R_HOME)/include
#LIBS+=-L$(R_HOME)/bin -L$(R_HOME)/lib -lR -lRblas
#############################################################################

#############################################################################
## MATLAB (disabled)
#############################################################################
#MATLAB_HOME = /state/partition1/apps/matlab/R2015a_x64
#INC+=-I$(MATLAB_HOME)/extern/include
#LIBS+=  -L$(MATLAB_HOME)/bin/glnxa64 -L$(MATLAB_HOME)/extern/include -leng
#LIBS+=  -lmat -lmex  -Wl,-rpath,$(MATLAB_HOME)/bin/glnxa64
#CFLAGS+= -DMATLAB
#FFLAGS+= -DMATLAB
#SRC+=$(wildcard $(BUILDDIR)/benchmarks/matlab/*.c)
#INC+=-I$(BUILDDIR)/benchmarks/matlab
#SRCFORTRAN_MATLAB=$(wildcard $(BUILDDIR)/benchmarks/matlab/matlabobjfunc.f90)
#############################################################################

export AR
export CC
export CCP
export FC
export CLIBS
export CFLAGS
export CPPFLAGS
export FLIBS
export FFLAGS

#############################################################################
# SOURCE FILES
#############################################################################
# FIX: Collect all systemsBiology/*.c then filter out benchmark-specific
#      files. They are re-added only under the correct BENCH value.
#############################################################################
SRC+=$(wildcard $(BUILDDIR)/benchmarks/python/*.c)
INC+=-I$(BUILDDIR)/benchmarks/python
SRC+=$(wildcard $(BUILDDIR)/benchmarks/bbob/*.c)
SRC+=$(wildcard $(BUILDDIR)/benchmarks/customized/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/input_module/input_module.c)
SRC+=$(wildcard $(BUILDDIR)/src/input_module/cJSON.c)
SRC+=$(wildcard $(BUILDDIR)/src/input_module/json_input.c)
SRC+=$(wildcard $(BUILDDIR)/src/output/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/structure_data/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/method_module/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/method_module/DE/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/method_module/eSS/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/*.c)

# CMA-ES (c-cmaes by Nikolaus Hansen, Apache 2.0 / LGPL 2.1)
CMAES_DIR = $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/c-cmaes/src
SRC += $(CMAES_DIR)/cmaes.c $(CMAES_DIR)/boundary_transformation.c

# fidesc: the C11 translation of fides 0.8.2 (a separate repository of the
# author, github.com/davidrpenas/fidesc, not public),
# copied in by tools/vendor_fidesc.sh; src/fidesc/VENDORED.md records the
# commit. Never edit src/fidesc/ by hand: change fidesc, then copy it again.
# This Makefile never reads the -MMD .d files, so a re-vendored header does not
# rebuild the objects that include it: run `make clean` after every copy. The
# list is explicit, not a wildcard, so a file fidesc adds cannot join the build
# unnoticed; it must equal the .c names `tools/vendor_fidesc.sh --list` prints
# and HPCOPT_SRC_FIDESC in CMakeLists.txt (suite block 1fv and
# validation/cmake_source_parity.sh check both). In SRC, so the objects are in
# OBJFILES (the link, `make clean`) like every other C file; their extra flags
# are the target-specific ones next to the pattern rules.
FIDESC_DIR := $(BUILDDIR)/src/fidesc
FIDESC_SRC := $(addprefix $(FIDESC_DIR)/,blas.c bounds.c clock.c eval.c \
              hessian.c hessinit.c l2spec.c lapack.c loop.c md5.c optimizer.c \
              options.c pyops_export.c roots.c stepops.c steps.c subproblem1d.c \
              subproblem_bounded.c subproblem_nd.c trace.c trust_region.c \
              version.c brentq.c)
SRC += $(FIDESC_SRC)

SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/scattersearchtypes.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/common_functions.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/coshade_profiles.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/coshade_init.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/funcevalinterface.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/qsort_mod.f90)
# outputhdf5.f90 WAS LISTED HERE AND HAS NEVER EXISTED. $(wildcard ...) of
# an absent path expands to nothing, so the build was correct and the line
# was a lie: it put a Fortran HDF5 module in the compile order, between
# qsort_mod and dhc, for a reader deciding where the HDF5 output lives.
# It lives in src/output/output_hdf5.c, reached from Fortran through
# savehdf5point. The wildcard is also what hid the mistake -- a plain
# filename would have failed the build the day it was typed.
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/dhc/dhc.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/localsolver.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/scattersearchfunctions.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/localsolve_one.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/parallelscattersearchfunctions.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/coshade_cooperation.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/scattersearch.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/cess.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/sacess.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/hyper.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/sacde.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/acessdist.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/essm.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/shade.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/coshade.f90)
SRCFORTRAN+=$(SRCFORTRAN_MATLAB)

INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/
INC+=-I$(BUILDDIR)/benchmarks/customized/
INC+=-I$(BUILDDIR)/benchmarks/bbob/


INC+=-I$(BUILDDIR)/include/
INC+=-I$(BUILDDIR)/include/input/
INC+=-I$(BUILDDIR)/include/method_module/
INC+=-I$(BUILDDIR)/include/method_module/eSS/
INC+=-I$(BUILDDIR)/include/structure_data/
INC+=-I$(BUILDDIR)/include/output/
INC+=-I$(BUILDDIR)/include/error/
INC+=-I$(BUILDDIR)/include/method_module_fortran/
INC+=-I$(BUILDDIR)/src/method_module_fortran/eSS/
INC+=-I$(BUILDDIR)/src/method_module_fortran/eSS/localsolvers
INC+=-I$(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/dhc
INC+=-I$(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/misqp
INC+=-I$(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/nl2sol
INC+=-I$(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/c-cmaes/src

INC+=  -I$(LIBRARY)/gsl-1.14 -I$(LIBRARY)/gsl-1.14/include  -I$(LIBRARY)/gsl-1.14/include/gsl
LIBS+= -L$(LIBRARY)/gsl-1.14/lib -lgsl
LIBS+=  -DEXPORT

INC+=-I$(LIBRARY)/nlopt/include
LIBS+=-L$(LIBRARY)/nlopt/lib64

# The default keeps the historical name so every existing script and job still
# finds it; the other toolchains get a suffix so the two builds can coexist.
ifeq ($(TOOLCHAIN),gnu-mpi)
PROG := bin/paralleltestbed_$(BENCH)
else
PROG := bin/paralleltestbed_$(BENCH)_$(TOOLCHAIN)
endif

# --- C++ (only the fides wrapper; see include/method_module/fides_wrap.hpp)
# OBJCPPFILES was already referenced by the `all` target but never defined.
CXX := mpicxx
FIDES_DIR := $(BUILDDIR)/benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/ThirdParty/fides-cpp
FIDES_INC := -I$(FIDES_DIR)/include \
             -I$(FIDES_DIR)/build/3rd_party/src/gsl-extern/include \
             -I$(BUILDDIR)/benchmarks/systemsBiology/lib_cell_cycle_petab/parPE/ThirdParty/blaze
# spdlog/fmt: the SYSTEM ones (1.7.0, fmt v7). libfides.a was compiled against
# them, not against the 1.10 copy in the group storage: mixing them gives an
# undefined reference to fmt::v7::detail::vformat_to.
FIDES_LIB := -L$(FIDES_DIR)/build/src -lfides -lspdlog -lfmt
SRCCPP += $(BUILDDIR)/src/method_module/fides_wrap.cpp

# --- NIST StRD (benchmarks/nist)
# Vendored C++17 port of the 27 NIST StRD nonlinear-regression problems; see
# benchmarks/nist/README.md for provenance and for what was left out.
# -ffp-contract=off is load-bearing, not cosmetic: without it the compiler may
# fuse a*b+c into a single-rounding FMA, which MATLAB never does, and one ulp of
# difference in a fitted value becomes orders of magnitude of relative
# difference in a residual that nearly cancels. The port is validated against
# the MATLAB original, so do not remove it and do not add -march=native (or any
# other flag that re-enables contraction) to these objects.
NIST_DIR := $(BUILDDIR)/benchmarks/nist
NIST_INC := -I$(NIST_DIR)/include -I$(NIST_DIR)/src
NIST_CXXFLAGS := -std=c++17 -O2 -fPIC -ffp-contract=off
# nist_capi.cpp is the exception-free extern "C" seam (task 7.2). It lives
# under src/ so that the $(NIST_DIR)/src/%.o rule below compiles it with
# EXACTLY the flags of the three port sources -- a seam built with different
# flags from the code it wraps is the kind of difference nobody looks for.
# Being in NIST_SRC also puts it in SRCCPP, which is what makes CORE link it,
# and in NIST_OBJ, which is what the tests below link.
NIST_SRC := $(NIST_DIR)/src/nist.cpp $(NIST_DIR)/src/nist_models.cpp \
            $(NIST_DIR)/src/nist_jacobian.cpp $(NIST_DIR)/src/nist_capi.cpp
NIST_OBJ := $(NIST_SRC:.cpp=.o)
SRCCPP += $(NIST_SRC)
INC += -I$(NIST_DIR)/include
# The framework benchmark (task 7.3): benchmarks/nist/nist_bench.c, which
# answers the output_function protocol and reaches the port ONLY through the
# extern "C" seam above. It is C, so it goes in SRC -- and therefore in
# OBJFILES, which is computed from SRC a few lines below, which is why this
# has to be here and not after it. -I$(NIST_DIR) is what lets this file and
# src/setup_benchmarks_HPC.c write #include "nist_bench.h"; the seam header
# is already covered by -I$(NIST_DIR)/include on the line above.
SRC += $(wildcard $(NIST_DIR)/*.c)
INC += -I$(NIST_DIR)
OBJCPPFILES := $(SRCCPP:.cpp=.o)

OBJFILES := $(SRC:.c=.o)
DEPFILES := $(SRC:.c=.d)

OBJN2SOL=$(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol/*.o

OBJFORTRANFILES := $(SRCFORTRAN:.f90=.o)
DEPFORTRANFILES := $(SRCFORTRAN:.f90=.d)
MODFORTRANFILES := $(SRCFORTRAN:.f90=.mod)

#############################################################################
# MAIN TARGET - conditional on BENCH
#############################################################################
all: stamp N2SOL $(OBJFORTRANFILES) $(OBJCPPFILES) $(PROG)

.PHONY: stamp
stamp:
	@echo $(TOOLCHAIN) > $(TCSTAMP)

#############################################################################
# BUILD TARGETS
#############################################################################
BLAS:
	cd $(BUILDDIR)/lib/BLAS && $(MAKE)

N2SOL:
	cd $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol && $(MAKE)

#############################################################################
# PATTERN RULES
#############################################################################
HDF5_18_INC=-I$(BUILDDIR)/benchmarks/systemsBiology/biopredynbench-main/source/lib/hdf5-1.8.12/include
$(BUILDDIR)/src/output/output_hdf5.o: $(BUILDDIR)/src/output/output_hdf5.c
	$(CC) -c $< -o $@ $(HDF5_18_INC) $(INC) $(CLIBS) $(CFLAGS) $(CPARALLEL) $(C_INCLUDES1) $(C_FLAGS1)

# THE SAME RULE AS THE GENERIC ONE BELOW, PLUS -ffp-contract=off, and it exists
# so that the flags benchmarks/nist/nist_bench.c is SHIPPED with are the flags
# it is TESTED with. validation/run_all_tests.sh block 5 and the CMake test both
# compile that file with -ffp-contract=off, because it is the file that turns a
# Jacobian and a residual vector into 2*J^T*R and is checked against a
# complex-step golden to 1e-12; the Makefile did not, so the object inside the
# CORE binary was the one object nobody had measured. There is no FMA in it
# today on this machine -- nothing passes -march= anything, and the count is
# zero -- which is exactly the kind of accident a flag is for.
#
# Stem length is what selects it: for ./benchmarks/nist/nist_bench.o this rule
# matches with the stem "nist_bench" and the generic rule with the whole path,
# and GNU make takes the shorter. The .cpp rule for $(NIST_DIR)/src is chosen
# the same way, and neither rule can claim the other's files: this one needs a
# .c that exists only in $(NIST_DIR), that one a .cpp that exists only in
# $(NIST_DIR)/src.
#
# -ffp-contract=off goes LAST because a later flag wins over an earlier one and
# $(CFLAGS) is where a future -ffp-contract=fast would arrive from.
$(NIST_DIR)/%.o: $(NIST_DIR)/%.c
	$(CC) -c $< -o $@ $(INC) $(CLIBS) $(CFLAGS) $(CPARALLEL) $(C_INCLUDES1) $(C_FLAGS1) -ffp-contract=off

%.o: %.c
	$(CC) -c $< -o $@ $(INC) $(CLIBS) $(CFLAGS) $(CPARALLEL) $(C_INCLUDES1) $(C_FLAGS1)

# The fidesc objects go through the generic rule above with the flags of the
# active toolchain plus three, appended through C_FLAGS1 (empty for every other
# object, so it is last on their line and nothing else on it sets -O):
#   -O3              fidesc is the one optimised C in this tree; the rest has no -O.
#   -DFX_BLAS_LINKED fidesc resolves its BLAS/LAPACK from this link's -lopenblas
#                    instead of dlopening its own numpy/scipy OpenBLAS copies.
#   -I$(FIDESC_DIR)  its headers, flattened into one directory by the vendor script.
# brentq.o (scipy's brentq, vendored inside fidesc) also gets -fvisibility=hidden,
# as in fidesc's own build. That is a linkage flag, not an optimisation flag: CORE
# is linked -Wl,--export-dynamic, and brentq is fidesc's only global symbol
# without the fx_/fides_ prefix, so without it brentq would sit in CORE's dynamic
# table where a dlopened library could bind to it.
# No FMA: the GNU toolchains compile for the default -march=x86-64, which has
# none, and -std=gnu11 allows contraction, so the march is all that keeps it out.
# Suite block 1fv compiles these sources with these very lines and counts the
# fused multiply-adds (zero); never add -march (or -mfma) here.
$(FIDESC_SRC:.c=.o): C_FLAGS1 += -O3 -DFX_BLAS_LINKED -I$(FIDESC_DIR)
$(FIDESC_DIR)/brentq.o: C_FLAGS1 += -fvisibility=hidden

# This rule beats the generic %.o: %.cpp below for the NIST objects: GNU make
# picks the pattern rule with the shortest stem, and here the stem is "nist"
# against "./benchmarks/nist/src/nist". That is deliberate. The generic rule
# does not pass -ffp-contract=off, and it injects FIDES_INC (blaze, gsl-extern)
# into a translation unit that must stay zero-dependency.
$(NIST_DIR)/src/%.o: $(NIST_DIR)/src/%.cpp
	$(CXX) -c $< -o $@ $(NIST_CXXFLAGS) $(NIST_INC)

%.o: %.cpp
	$(CXX) -c $< -o $@ -std=c++17 -O2 -fPIC $(FIDES_INC) -I$(BUILDDIR)/include/method_module

%.o: %.f90
	$(FC) -c $< -o $@ $(LIBS) $(INC) $(FLIBS) $(FFLAGS) $(FPARALLEL)
	@mv $(BUILDDIR)/*.mod $(BUILDDIR)/include/method_module_fortran/ 2>/dev/null || true

#############################################################################
# LINK
#############################################################################
# $(OBJFORTRANFILES) belongs here because the link line below uses it.
# Without it, editing a .f90 recompiled the object and never relinked:
# make succeeded and the binary kept the old Fortran, with nothing to
# show that it had.
$(PROG): $(OBJFILES) $(OBJCPPFILES) $(OBJFORTRANFILES)
	$(CC) -Wl,--export-dynamic -o $(PROG)$(TERM_PE) $(MISQP) $(INC) $(INCPARPE) $(BLAS) \
		$(OBJN2SOL) $(OBJB6FILES) $(OBJFILES) $(OBJCPPFILES) $(OBJFORTRANFILES) \
		$(LIBS) $(CLIBS) $(FLIBS) $(CPARALLEL) -lm \
		$(LIBPARPE) $(LDLIBS) $(CPPFLAGS) $(CFLAGS) $(FIDES_LIB) -lstdc++


#############################################################################
# NIST TESTS
#############################################################################
# The port carries its own suite (upstream runs it under ctest). It is not a
# framework benchmark yet: these nine executables link the three NIST objects
# and nothing else of lib_hpcopt. Flags and -D defines mirror the upstream
# CMakeLists.txt, kept next to the sources as CMakeLists.txt.upstream.
NIST_TEST_DIR := $(NIST_DIR)/test
NIST_TEST_NAMES := test_smoke test_data test_problem test_golden test_certified \
                   test_invalid test_jacobian test_jacobian_std test_stationarity \
                   test_capi
NIST_TEST_BINS := $(addprefix $(NIST_TEST_DIR)/,$(NIST_TEST_NAMES))
# Baked in at compile time, as upstream does with CMAKE_CURRENT_SOURCE_DIR, so
# the executables do not depend on the working directory they are run from.
NIST_GOLDEN_PATH := $(abspath $(NIST_TEST_DIR)/golden/nist_golden.csv)
NIST_JAC_PATH := $(abspath $(NIST_TEST_DIR)/golden/nist_golden_jac.csv)
NIST_TEST_DEFS := -DNIST_GOLDEN_PATH=\"$(NIST_GOLDEN_PATH)\" \
                  -DNIST_JAC_PATH=\"$(NIST_JAC_PATH)\"

$(NIST_TEST_DIR)/%: $(NIST_TEST_DIR)/%.cpp $(NIST_OBJ)
	$(CXX) $< -o $@ $(NIST_CXXFLAGS) $(NIST_INC) -I$(NIST_TEST_DIR) \
		$(NIST_TEST_DEFS) $(NIST_OBJ)

# test_capi is the one test that is NOT C++. It is a C translation unit that
# has never seen a C++ header, linked against the same objects CORE links, so
# it exercises the seam the way the task 7.3 benchmark will; a seam only ever
# compiled by the C++ compiler proves nothing about the thing it exists for.
# This explicit rule beats the pattern rule above, which would go looking for
# a test_capi.cpp that does not exist. gcc and not $(CXX) for the same reason
# the test is in C; -lstdc++ (and -lm) supply what the C++ objects need.
NIST_TEST_CFLAGS := -std=gnu11 -O2 -Wall -Wextra -ffp-contract=off
$(NIST_TEST_DIR)/test_capi: $(NIST_TEST_DIR)/test_capi.c $(NIST_OBJ)
	gcc $< -o $@ $(NIST_TEST_CFLAGS) -I$(NIST_DIR)/include $(NIST_OBJ) \
		-lstdc++ -lm

# NIST_GOLDEN_IDS / NIST_JAC_IDS: upstream sets them to "all" through
# set_tests_properties; left unset the two golden tests cover a subset only.
.PHONY: nist-tests
nist-tests: $(NIST_TEST_BINS)
	@pass=0; fail=0; \
	for t in $(NIST_TEST_NAMES); do \
		if NIST_GOLDEN_IDS=all NIST_JAC_IDS=all $(NIST_TEST_DIR)/$$t >/dev/null 2>&1; then \
			echo "PASS $$t"; pass=`expr $$pass + 1`; \
		else \
			echo "FAIL $$t"; \
			NIST_GOLDEN_IDS=all NIST_JAC_IDS=all $(NIST_TEST_DIR)/$$t || true; \
			fail=`expr $$fail + 1`; \
		fi; \
	done; \
	echo "nist-tests: $$pass/$(words $(NIST_TEST_NAMES)) passed"; \
	test $$fail -eq 0

# bin/nist_info is the build-time ORACLE for tools/gen_nist_inputs.py, not a
# test. The generator has to write a real <dim>/<lb>/<ub> into every NIST input,
# because the XML validator counts lb/ub against dim during the parse -- long
# before setup_nist_benchmark replaces all three from the C API -- and those
# three numbers belong to the certified problem and to nothing else. Reading
# them from the same seam the library calls keeps them out of the generator's
# source, where a copy could drift away from the port without anything failing.
#
# Its source is under $(NIST_DIR)/tools/ and NOT in $(NIST_DIR) itself, where
# the `SRC += $(wildcard $(NIST_DIR)/*.c)` above would sweep it into OBJFILES
# and link a second main() into the CORE binary. gcc rather than $(CXX),
# -I$(NIST_DIR)/include and -lstdc++ for the same three reasons test_capi has
# them. bin/ is git-ignored, so the helper is a build product: the generator
# runs it and fails loudly when it is absent.
NIST_INFO_SRC := $(NIST_DIR)/tools/nist_info.c
NIST_INFO_BIN := bin/nist_info
$(NIST_INFO_BIN): $(NIST_INFO_SRC) $(NIST_OBJ)
	gcc $< -o $@ $(NIST_TEST_CFLAGS) -I$(NIST_DIR)/include $(NIST_OBJ) \
		-lstdc++ -lm

.PHONY: nist-info
nist-info: $(NIST_INFO_BIN)
	@echo "nist-info: $(NIST_INFO_BIN) built, $$($(NIST_INFO_BIN) | wc -l) problems"

#############################################################################
# CLEAN TARGETS
#############################################################################
# The binaries are removed by name pattern with the CMake one excluded: a
# `$(PROG)*` glob also matched bin/paralleltestbed_CORE_cmake, so a Makefile
# `clean` deleted the CMake build's output (phase-8 gate, recorded; fixed here).
# bin/nist_info stays across `clean` too -- CMake's ctest block 6 needs it and
# `make nist-info` rebuilds it when the port sources are newer; veryclean drops it.
clean:
	rm -f $(TCSTAMP)
	[ -d bin ] && find bin -maxdepth 1 -name 'paralleltestbed_$(BENCH)*' ! -name '*_cmake' -exec rm -f {} + || true
	rm -f $(OBJFILES) $(DEPFILES)
	rm -f $(OBJFORTRANFILES) $(DEPFORTRANFILES) $(MODFORTRANFILES)
	rm -f $(NIST_OBJ) $(NIST_TEST_BINS)
cleanobj:
	rm -f $(OBJFORTRANFILES) $(DEPFORTRANFILES) $(MODFORTRANFILES)

veryclean:
	[ -d bin ] && find bin -maxdepth 1 -name 'paralleltestbed_*' ! -name '*_cmake' -exec rm -f {} + || true
	rm -f $(NIST_OBJ) $(NIST_TEST_BINS) $(NIST_INFO_BIN)
	rm -f $(OBJFILES) $(DEPFILES)
	rm -f $(OBJFORTRANFILES) $(DEPFORTRANFILES) $(MODFORTRANFILES)
	rm -f $(BUILDDIR)/include/method_module_fortran/*.mod
	cd $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol && $(MAKE) clean
	cd $(BUILDDIR)/lib/BLAS && $(MAKE) clean
