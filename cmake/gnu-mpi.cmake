# Toolchain: gnu-mpi -- gcc/gfortran wrapped by OpenMPI.  This is the default and
# the one the Makefile builds with (TOOLCHAIN=gnu-mpi, the value in .toolchain).
#
# The compilers are named, not pathed, on purpose.  The Makefile says CC:=mpicc
# and lets the module system decide which OpenMPI that is; the binary in bin/
# was linked against OpenMPI 4.1.1 because env_vars_export.sh loads
# openmpi/4.1.1_ft3 *after* whatever the caller had loaded.  Hard-coding a path
# here would silently disagree with the Makefile the first time the module set
# changes, so we resolve through PATH exactly as the Makefile does.  See
# cmake/README.md for the environment to load before configuring.

set(CMAKE_SYSTEM_NAME Linux)

set(CMAKE_C_COMPILER       mpicc  CACHE FILEPATH "C compiler (OpenMPI wrapper)")
set(CMAKE_CXX_COMPILER     mpicxx CACHE FILEPATH "C++ compiler (OpenMPI wrapper)")
set(CMAKE_Fortran_COMPILER mpif90 CACHE FILEPATH "Fortran compiler (OpenMPI wrapper)")

# Consumed by the top-level CMakeLists.txt to pick the defaults of HPCOPT_MPI
# and to name the executable the way the Makefile names it.
set(HPCOPT_TOOLCHAIN_ID  "gnu-mpi")
set(HPCOPT_MPI_DEFAULT   ON)
