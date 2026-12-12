BUILDDIR=.
LIBRARY=$(BUILDDIR)/lib

# CONFIGURE THIS PATHS
PATHPARPE=$(abspath $(BUILDDIR)/../parPE)
PATHHDF5=/opt/cesga/2020/software/Compiler/gcccore/system/hdf5/1.12.1
PATHBOOST=/opt/cesga/2020/software/Compiler/gcccore/system/boost/1.68.0/lib64
PATHIPOPT=$(PATHPARPE)/ThirdParty/Ipopt-releases-3.13.3/install
PATHHSL=$(PATHPARPE)/ThirdParty/Ipopt-releases-3.13.3/ThirdParty-HSL/install
LIBPARPE+=/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.1.1_ft3/lib64/libmpi.so


INTERNAL_PKG_CONFIG := $(PATHIPOPT)/lib/pkgconfig:$(PATHHSL)/lib/pkgconfig:$(PKG_CONFIG_PATH)

export PKG_CONFIG_PATH := $(INTERNAL_PKG_CONFIG)
export LD_LIBRARY_PATH := $(PATHIPOPT)/lib:$(PATHHSL)/install/lib:$(LD_LIBRARY_PATH)

#LIBPARPE+=/opt/cesga/easybuild-cesga/software/Compiler/gcccore/6.4.0/szip/2.1.1/lib/libsz.so
#LIBPARPE+=/opt/cesga/easybuild-cesga/software/Compiler/gcccore/6.4.0/zlib/1.2.11/lib64/libz.so
#LIBPARPE+=/usr/lib64/libdl.so
#LIBPARPE+=/usr/lib64/libm.so

#############################################################################
## PARALLEL GCC/GFORTRAN - OPENMP
#############################################################################
CC:=gcc
FC:=gfortran
CPP:=g++
CLIBS+=  -lsz -std=gnu11 -lstdc++ -lpthread -lrt -lgfortran  -cpp -MMD -lm -ldl -lz
CFLAGS+= -O3 -cpp -DGNU -lhdf5_cpp -lhdf5_hl_cpp -lhdf5_hl -lhdf5 -lopenblas -lstdc++fs


CPARALLEL+=#-DOPENMP -DMPI2 -fopenmp -lmpi
FLIBS+=
FFLAGS+= -O3 -cpp -DGNU  -fallow-argument-mismatch -std=gnu
FPARALLEL+=#-DOPENMP -DMPI2 -DGNU -fopenmp


#LIBS+= -L$(LIBRARY)/BLAS -lblas
INC+=  -I$(LIBRARY)/misqp/gnu
LIBS+= -L$(LIBRARY)/misqp/gnu
MISQP=   $(LIBRARY)/misqp/gnu/libmisqp.so
#############################################################################
# specific benchmarks
#############################################################################
# ADD BENCHMARKS FILES SECTION
#############################################################################

INCPARPE_LOCAL+=-I$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_0/model -DPEtab_PL_v3_0_0
LIBPARPE_LOCAL+=$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_0/build/model/libPEtab_PL_v3_0_0.a -DPEtab_PL_v3_0_0
DIR_PEtab_PL_v3_0_0_build := $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_0/build

INCPARPE_LOCAL+=-I$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_1/model -DPEtab_PL_v3_0_1
LIBPARPE_LOCAL+=$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_1/build/model/libPEtab_PL_v3_0_1.a -DPEtab_PL_v3_0_1
DIR_PEtab_PL_v3_0_1_build := $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_1/build

INCPARPE_LOCAL+=-I$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_1_0/model -DPEtab_PL_v3_1_0
LIBPARPE_LOCAL+=$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_1_0/build/model/libPEtab_PL_v3_1_0.a -DPEtab_PL_v3_1_0
DIR_PEtab_PL_v3_1_0_build := $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_1_0/build

INCPARPE_LOCAL+=-I$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_2_0/model -DPEtab_PL_v3_2_0
LIBPARPE_LOCAL+=$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_2_0/build/model/libPEtab_PL_v3_2_0.a -DPEtab_PL_v3_2_0
DIR_PEtab_PL_v3_2_0_build := $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_2_0/build

INCPARPE_LOCAL+=-I$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise/model -DPEtab_PL_v4_0_0
LIBPARPE_LOCAL+=$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise/build/model/libPEtab_PL_v4_0_0_estimate_noise.a -DPEtab_PL_v4_0_0
DIR_PEtab_PL_v4_0_0_estimate_noise_build := $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise/build

#############################################################################
# END BENCHMARKS FILES SECTION
##############################################################################

INCPARPE=$(INCPARPE_LOCAL)
LIBPARPE=$(LIBPARPE_LOCAL)
############################################################################

INCPARPE+=-I$(PATHPARPE)/include
INCPARPE+=-I$(PATHPARPE)/ThirdParty/gsl
INCPARPE+=-I$(PATHPARPE)/deps/AMICI/include
INCPARPE+=-I$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/include
INCPARPE+=-I$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse/include
LIBPARPE+=$(PATHBOOST)/libboost_serialization.so.1.68.0
LIBPARPE+=$(PATHIPOPT)/lib/libipopt.so
#LIBPARPE+=$(PATHCERES)/lib64/libceres.a
LIBPARPE+=$(PATHPARPE)/build/libparpe.a
LIBPARPE+=$(PATHPARPE)/build/src/parpeamici/libparpeamici.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/build/libamici.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_nvecserial.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolband.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolklu.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolpcg.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolspbcgs.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolspfgmr.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunmatrixband.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunmatrixdense.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunmatrixsparse.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunnonlinsolfixedpoint.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunnonlinsolnewton.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_cvodes.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_idas.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//KLU/Lib/libklu.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//COLAMD/Lib/libcolamd.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//BTF/Lib/libbtf.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//AMD/Lib/libamd.a
LIBPARPE+=$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//SuiteSparse_config/libsuitesparseconfig.a
LIBPARPE+=$(PATHPARPE)/build/src/parpeloadbalancer/libparpeloadbalancer.a
LIBPARPE+=$(PATHPARPE)/build/src/parpeoptimization/libparpeoptimization.a
LIBPARPE+=$(PATHPARPE)/build/src/parpecommon/libparpecommon.a
LIBPARPE+=$(PATHHDF5)/lib/libhdf5_cpp.so
LIBPARPE+=$(PATHHDF5)/lib/libhdf5_hl_cpp.so
LIBPARPE+=$(PATHHDF5)/lib/libhdf5_hl.so
LIBPARPE+=$(PATHHDF5)/lib/libhdf5.so
#LIBPARPE+=/path/to/openmpi/lib/libmpi.so

# --- Fat .so: static archives to embed via --whole-archive ---
# NOTE: libgslcblas.a is excluded — it has R_X86_64_32 relocations that gold rejects.
#       libgsl.a is included to embed gsl_rng_mt19937 (a global data object).
LIBPARPE_STATIC := \
	$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_0/build/model/libPEtab_PL_v3_0_0.a \
	$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_1/build/model/libPEtab_PL_v3_0_1.a \
	$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_1_0/build/model/libPEtab_PL_v3_1_0.a \
	$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_2_0/build/model/libPEtab_PL_v3_2_0.a \
	$(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise/build/model/libPEtab_PL_v4_0_0_estimate_noise.a \
	$(PATHPARPE)/build/libparpe.a \
	$(PATHPARPE)/build/src/parpeamici/libparpeamici.a \
	$(PATHPARPE)/build/src/parpeloadbalancer/libparpeloadbalancer.a \
	$(PATHPARPE)/build/src/parpeoptimization/libparpeoptimization.a \
	$(PATHPARPE)/build/src/parpecommon/libparpecommon.a \
	$(PATHPARPE)/deps/AMICI/build/libamici.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_nvecserial.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_generic.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolband.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsoldense.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolklu.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolpcg.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolspbcgs.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolspfgmr.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolspgmr.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunlinsolsptfqmr.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunmatrixband.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunmatrixdense.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunmatrixsparse.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunnonlinsolfixedpoint.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_sunnonlinsolnewton.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_cvodes.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/sundials/build/lib64/libsundials_idas.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//KLU/Lib/libklu.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//COLAMD/Lib/libcolamd.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//BTF/Lib/libbtf.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//AMD/Lib/libamd.a \
	$(PATHPARPE)/deps/AMICI/ThirdParty/SuiteSparse//SuiteSparse_config/libsuitesparseconfig.a \
	$(LIBRARY)/gsl-1.14/lib/libgsl.a

# --- Fat .so: shared objects kept as external dynamic dependencies ---
LIBPARPE_DYNAMIC := \
	$(PATHBOOST)/libboost_serialization.so.1.68.0 \
	$(PATHIPOPT)/lib/libipopt.so \
	$(PATHHDF5)/lib/libhdf5_cpp.so \
	$(PATHHDF5)/lib/libhdf5_hl_cpp.so \
	$(PATHHDF5)/lib/libhdf5_hl.so \
	$(PATHHDF5)/lib/libhdf5.so \
	/opt/cesga/2020/software/Compiler/gcc/system/openmpi/4.1.1_ft3/lib64/libmpi.so
#LIBPARPE+=/opt/cesga/easybuild-cesga/software/Compiler/gcccore/6.4.0/szip/2.1.1/lib/libsz.so
#LIBPARPE+=/opt/cesga/easybuild-cesga/software/Compiler/gcccore/6.4.0/zlib/1.2.11/lib64/libz.so
#LIBPARPE+=/usr/lib64/libdl.so
#LIBPARPE+=/usr/lib64/libm.so
#############################################################################
## PARALLEL ICC/IFORT - INTELMPI
############################################################################
#CC:=   mpiicc
#FC:=   mpiifort
#AR:=   xiar#
#LD:=   xild#
#CLIBS+=  -cxxlib -lrt -lhdf5  -limf -lifcore
#CLIBS+=  -lm -MMD -lz
#CFLAGS+= -O3 -DINTEL -ipo -xHost -DINTEL
#CPARALLEL+= -openmp -pthread -mt_mpi  -DOPENMP -DMPI2
#FLIBS+=  -cxxlib
#FFLAGS+= -O3 -fpp -ipo -xHost -fpp -DEXPOR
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
#AR:=   xiar#
#LD:=   xild#
#CLIBS+=  -cxxlib -lrt -lhdf5  -lxml2 -limf -lifcore
#CLIBS+=  -lm -MMD -lz
#CFLAGS+= -O3 -ipo -xHost -DINTEL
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
#CLIBS+= -lstdc++ -lpthread -lrt -lgfortran  -cpp -MMD -lm -ldl -lz
#CFLAGS+= -O3 -cpp -DGNU 
#FLIBS+=
#FFLAGS+= -O3 -cpp -DGNU   
#LIBS+= -L$(LIBRARY)/BLAS -lblas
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
#AR:=   xiar#
#LD:=   xild#
#CLIBS+=  -cxxlib -lrt -lhdf5  -lxml2 -limf -lifcore  -lm -MMD -lz 
#CFLAGS+= -O3 -ipo -xHost -DINTEL
#FLIBS+=  -cxxlib 
#FFLAGS+= -O3 -ipo -xHost -fpp -DEXPORT -DINTEL 
#BLAS+= $(LIBRARY)/BLAS/libblas.a  
#LIBS+= -L$(LIBRARY)/BLAS -lblas
#INC+=  -I$(LIBRARY)/misqp/intel
#LIBS+= -L$(LIBRARY)/misqp/intel
#MISQP=   $(LIBRARY)/misqp/intel/libmisqp.so
#############################################################################

#############################################################################
## XML
#############################################################################
INC+= -I$(LIBRARY)/libxml2/include
LIBS+= -L$(LIBRARY)/libxml2/lib -lxml2 
#############################################################################

#############################################################################
## HDF5
#############################################################################
#INC+=-I$(LIBRARY)/hdf5-1.8.12/include
#LIBS+=-L$(LIBRARY)/hdf5-1.8.12/lib  -lhdf5 
#############################################################################

#############################################################################
## R
#############################################################################
#R_HOME=/usr/lib64/R 
#INC+=-I$(R_HOME)/include
#LIBS+=-L$(R_HOME)/bin -L$(R_HOME)/lib -lR -lRblas
#INC+=-I/usr/lib64/R/include
#LIBS+=-L/usr/lib64/R/bin -L/usr/lib64/R/lib -lR -lRblas
#############################################################################

#############################################################################
## MATLAB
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
SRC+=$(wildcard $(BUILDDIR)/benchmarks/bbob/*.c)
SRC+=$(wildcard $(BUILDDIR)/benchmarks/customized/*.c)
SRC+=$(wildcard $(BUILDDIR)/benchmarks/systemsBiology/*.c)
SRC+=$(wildcard $(BUILDDIR)/benchmarks/systemsBiology/others/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/input_module/input_module.c)
SRC+=$(wildcard $(BUILDDIR)/src/output/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/structure_data/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/method_module/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/method_module/DE/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/method_module/eSS/*.c)
SRC+=$(wildcard $(BUILDDIR)/src/*.c)
SRC+=$(wildcard $(BUILDDIR)/benchmarks/systemsBiology/parPE/*.c)



SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/scattersearchtypes.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/common_functions.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/funcevalinterface.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/qsort_mod.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/outputhdf5.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/dhc/dhc.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/misqp/misqp_interface.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/localsolver.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/scattersearchfunctions.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/localsolverinterfacec.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/parallelscattersearchfunctions.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/scattersearch.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/cess.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/sacess.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/hyper.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/sacde.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/acessdist.f90)
SRCFORTRAN+=$(wildcard $(BUILDDIR)/src/method_module_fortran/eSS/essm.f90)
SRCFORTRAN+=$(SRCFORTRAN_MATLAB)
#SRCAMIGO+=$(wildcard $(AMIGO_PATH)/src/src_cvodes/*.c)
#SRCAMIGO+=$(wildcard $(AMIGO_PATH)/src/src_amigo/*.c)
#SRCAMIGO+=$(wildcard $(AMIGO_PATH)/src/src_fullC/*.c)
#SRCAMIGO+=$(wildcard $(AMIGO_PATH)/src/src_julia/*.c)
#SRCAMIGO+=$(wildcard $(AMIGO_PATH)/src/src_SRES/*.c)


#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/fly/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/util/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B5/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B4/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B3/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B2/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B1/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/others/circadian/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/others/Nfkb/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/others/3-step_pathway/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/MINLP/HePG2/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/MINLP/SSP/
#INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/MINLP/HPN-DREAM/
INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/
INC+=-I$(BUILDDIR)/benchmarks/systemsBiology/parPE
INC+=-I$(BUILDDIR)/benchmarks/customized/
INC+=-I$(BUILDDIR)/benchmarks/bbob/
#INC+=-I$(BUILDDIR)/include/method_module/DE/
#INC+=-I$(BUILDDIR)/include/bbob/
#INC+=-I$(AMIGO_PATH)/include/include_cvodes/
#INC+=-I$(AMIGO_PATH)/include/include_amigo/
#INC+=-I$(AMIGO_PATH)/include/include_SRES/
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

INC+=  -I$(LIBRARY)/gsl-1.14 -I$(LIBRARY)/gsl-1.14/include  -I$(LIBRARY)/gsl-1.14/include/gsl
LIBS+= -L$(LIBRARY)/gsl-1.14/lib -lgsl
LIBS+=  -fPIC -DEXPORT #-lAMIGO -fPIC -DEXPORT
#LIBS+= -L$(AMIGO_PATH)/lib
#LIBS+= $(LIBPARPE)
PROG := bin/lib_cell_cycle_petab_bench

OBJFILES := $(SRC:.c=.o)
DEPFILES := $(SRC:.c=.d)

OBJN2SOL=$(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol/*.o
#OBJB6FILES+=$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/util/*.o
#OBJB6FILES+=$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/fly/*.o
#OBJB6FILES+=$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/*.o
#DEPB6FILES+=$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/util/*.d
#DEPB6FILES+=$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/fly/*.d
#DEPB6FILES+=$(BUILDDIR)/benchmarks/systemsBiology/BioPredyn/B6/*.d

OBJFORTRANFILES := $(SRCFORTRAN:.f90=.o)
DEPFORTRANFILES := $(SRCFORTRAN:.f90=.d)
MODFORTRANFILES := $(SRCFORTRAN:.f90=.mod)

#OBJAMIGO := $(SRCAMIGO:.c=.o)
#DEPAMIGO := $(SRCAMIGO:.c=.d)	


all: N2SOL PARPE $(OBJFORTRANFILES) $(PROG)

BLAS:
	cd $(BUILDDIR)/lib/BLAS && $(MAKE) 

N2SOL:
	cd $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol && $(MAKE) 	

PARPE_CMAKE_FLAGS = \
	-DPKG_CONFIG_USE_CMAKE_PREFIX_PATH=ON \
	-DAmici_DIR=$(PATHPARPE)/deps/AMICI/build \
	-DParPE_DIR=$(PATHPARPE)/build/ \
	-DCMAKE_PREFIX_PATH="$(PATHIPOPT);$(PATHPARPE)/build" \
	-DHDF5_DIR=$(PATHHDF5) \
	-DCMAKE_CXX_FLAGS:STRING="-I$(PATHPARPE)/include -I$(PATHPARPE)/include/parpeamici -I$(PATHPARPE)/build/src" \
	-DHDF5_C_LIBRARY_hdf5=$(PATHHDF5)/lib/libhdf5.so \
	-DHDF5_C_LIBRARY_hdf5_hl=$(PATHHDF5)/lib/libhdf5_hl.so

PARPE:
	rm -f $(BUILDDIR)/benchmarks/systemsBiology/*.o
	rm -f $(BUILDDIR)/benchmarks/systemsBiology/parPE/*.o
	
	if [ -d "$(DIR_PEtab_PL_v3_0_0_build)"  ]; then \
		cd $(DIR_PEtab_PL_v3_0_0_build) && $(MAKE);  \
	else \
		mkdir -p $(DIR_PEtab_PL_v3_0_0_build) && cd $(DIR_PEtab_PL_v3_0_0_build) && \
		PKG_CONFIG_PATH="$(INTERNAL_PKG_CONFIG)" cmake .. $(PARPE_CMAKE_FLAGS) && $(MAKE); \
	fi
	
	if [ -d "$(DIR_PEtab_PL_v3_0_1_build)"  ]; then \
		cd $(DIR_PEtab_PL_v3_0_1_build) && $(MAKE);  \
	else \
		mkdir -p $(DIR_PEtab_PL_v3_0_1_build) && cd $(DIR_PEtab_PL_v3_0_1_build) && \
		PKG_CONFIG_PATH="$(INTERNAL_PKG_CONFIG)" cmake .. $(PARPE_CMAKE_FLAGS) && $(MAKE); \
	fi
	
	if [ -d "$(DIR_PEtab_PL_v3_1_0_build)"  ]; then \
		cd $(DIR_PEtab_PL_v3_1_0_build) && $(MAKE);  \
	else \
		mkdir -p $(DIR_PEtab_PL_v3_1_0_build) && cd $(DIR_PEtab_PL_v3_1_0_build) && \
		PKG_CONFIG_PATH="$(INTERNAL_PKG_CONFIG)" cmake .. $(PARPE_CMAKE_FLAGS) && $(MAKE); \
	fi
	
	if [ -d "$(DIR_PEtab_PL_v3_2_0_build)"  ]; then \
		cd $(DIR_PEtab_PL_v3_2_0_build) && $(MAKE);  \
	else \
		mkdir -p $(DIR_PEtab_PL_v3_2_0_build) && cd $(DIR_PEtab_PL_v3_2_0_build) && \
		PKG_CONFIG_PATH="$(INTERNAL_PKG_CONFIG)" cmake .. $(PARPE_CMAKE_FLAGS) && $(MAKE); \
	fi
	
	if [ -d "$(DIR_PEtab_PL_v4_0_0_estimate_noise_build)"  ]; then \
		cd $(DIR_PEtab_PL_v4_0_0_estimate_noise_build) && $(MAKE);  \
	else \
		mkdir -p $(DIR_PEtab_PL_v4_0_0_estimate_noise_build) && cd $(DIR_PEtab_PL_v4_0_0_estimate_noise_build) && \
		PKG_CONFIG_PATH="$(INTERNAL_PKG_CONFIG)" cmake .. $(PARPE_CMAKE_FLAGS) && $(MAKE); \
	fi

#libAMIGO.a :  $(OBJAMIGO)  
#	$(CC) $^ -shared -o $(AMIGO_PATH)/lib/libAMIGO.so 
# $(AR) r $(AMIGO_PATH)/lib/libAMIGO.a $^ $(OBJN2SOLFILES)
%.o: %.c
	$(CC)  -c $< -o $@  $(INC) $(INCPARPE) $(CLIBS) $(CFLAGS) $(CPARALLEL) -fPIC $(C_INCLUDES1) $(C_FLAGS1) 

%.o: %.f90
	$(FC) -c $< -o $@ $(LIBS) $(INC) $(FLIBS) $(FFLAGS) $(FPARALLEL)
	@mv $(BUILDDIR)/*.mod $(BUILDDIR)/include/method_module_fortran/
	
$(PROG) : $(OBJFILES)
	$(CC) -shared -fPIC -o $(PROG).so \
		$(OBJFILES) $(OBJFORTRANFILES) \
		$(INC) $(INCPARPE) \
		-Wl,--allow-multiple-definition -Wl,--whole-archive $(LIBPARPE_STATIC) -Wl,--no-whole-archive \
		$(LIBPARPE_DYNAMIC) \
		$(LIBS) $(CLIBS) -lstdc++ -lgfortran
	$(AR) -r $(PROG).a  $(BLAS) $(OBJN2SOL) $(OBJFILES) $(OBJFORTRANFILES)
	#$(CPP) -o $(PROG) $(MISQP) $(INC) $(INCPARPE) $(BLAS) $(OBJN2SOL) $(OBJB6FILES) $(OBJFILES) $(OBJFORTRANFILES)  $(LIBS) $(CLIBS) $(FLIBS) $(CPARALLEL) $(LIBPARPE) $(CPPFLAGS) $(CFLAGS) $(LIBS1)
	#$(CC) -o $(PROG) $(MISQP) $(INC) $(INCPARPE) $(BLAS) $(OBJN2SOL) $(OBJB6FILES) $(OBJFILES) $(OBJFORTRANFILES)  $(LIBS)  $(CLIBS) $(FLIBS) $(CPARALLEL)  -lm $(LIBPARPE) $(CPPFLAGS) $(CFLAGS) -lstdc++


clean :
	rm -f $(PROG)* $(OBJFILES) $(DEPFILES)
	rm -f $(OBJFORTRANFILES) $(DEPFORTRANFILES) $(MODFORTRANFILES)

cleanobj:
	rm -f $(OBJFORTRANFILES) $(DEPFORTRANFILES) $(MODFORTRANFILES)

veryclean :
	rm -f $(PROG)* $(OBJFILES) $(DEPFILES)
	rm -f $(OBJFORTRANFILES) $(DEPFORTRANFILES) $(MODFORTRANFILES)
	rm -f $(BUILDDIR)/include/method_module_fortran/*.mod
	cd $(BUILDDIR)/src/method_module_fortran/eSS/localsolvers/nl2sol/src_nl2sol && $(MAKE) clean
	cd $(BUILDDIR)/lib/BLAS && make clean
	rm -Rf $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_0/build
	rm -Rf $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_0_1/build
	rm -Rf $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_1_0/build
	rm -Rf $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v3_2_0/build
	rm -Rf $(BUILDDIR)/benchmarks/systemsBiology/parPE/parpe_PEtab_PL_v4_0_0_estimate_noise/build 
