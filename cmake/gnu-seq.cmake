# Toolchain: gnu-seq -- plain gcc/gfortran, no MPI.
#
# This is the build ScatterSearch and shade need: with -DMPI2 defined
# input_module.c refuses to start them with ERROR[31].  Sequential here means
# "without MPI", not "without libgomp": -fopenmp is still passed, because
# libfides.a is built with OpenMP and pulls in GOMP symbols.  That is why
# HPCOPT_OPENMP stays ON while HPCOPT_MPI goes OFF -- see the comment on
# HPCOPT_OPENMP in the top-level CMakeLists.txt.

set(CMAKE_SYSTEM_NAME Linux)

set(CMAKE_C_COMPILER       gcc      CACHE FILEPATH "C compiler")
set(CMAKE_CXX_COMPILER     g++      CACHE FILEPATH "C++ compiler")
set(CMAKE_Fortran_COMPILER gfortran CACHE FILEPATH "Fortran compiler")

set(HPCOPT_TOOLCHAIN_ID  "gnu-seq")
set(HPCOPT_MPI_DEFAULT   OFF)
